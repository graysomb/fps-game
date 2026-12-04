#define main fps_application_main
#include "../fps_ray.c"
#undef main

typedef enum {
    ORDINARY,
    STRUCTURAL,
    MIXED
} TestMaterial;

typedef struct {
    const char *name;
    TestMaterial material;
    int side;
    bool cavity;
} MaterialFixture;

typedef struct {
    float compression;
    float shear;
} MaterialStrain;

static bool fixture_failure(const MaterialFixture *fixture, const char *reason)
{
    fprintf(stderr, "%s: %s\n", fixture->name, reason);
    return false;
}

static bool is_structural_cell(TestMaterial material, int x, int side)
{
    return material == STRUCTURAL || (material == MIXED && x < side / 2);
}

static MaterialStrain corner_strain(Particle *const corners[8], float edge)
{
    float width = 0.0f, shear = 0.0f;
    for (int c = 0; c < 8; ++c) {
        if (!(c & 1)) width += corners[c | 1]->pos.x - corners[c]->pos.x;
        if (!(c & 2)) shear += corners[c | 2]->pos.x - corners[c]->pos.x;
    }
    return (MaterialStrain){1.0f - width / (4.0f * edge), shear / (4.0f * edge)};
}

static bool sample_fixture(const MaterialFixture *fixture, MaterialStrain strain[2])
{
    debug_reset_world();
    worldPeriodic = false;
    const int side = fixture->side;
    const int occupied = side * side * side - fixture->cavity;
    const int base_y = 24;
    int seed = -1;
    for (int y = 0; y < side; ++y) for (int z = 0; z < side; ++z)
        for (int x = 0; x < side; ++x) {
            if (fixture->cavity && x == 1 && y == 1 && z == 1) continue;
            int type = is_structural_cell(fixture->material, x, side)
                ? VOXEL_TYPE_STRUCTURAL : VOXEL_TYPE_SOLID;
            int id = add_static_voxel_at_grid(x, base_y + y, z, WHITE, type);
            if (id < 0) return fixture_failure(fixture, "static placement failed");
            if (seed < 0) seed = id;
        }
    debug_rebuild_world_state();
    if (!activate_static_voxel_for_tether(seed, 0, ACTIVATION_TETHER_BELIEF))
        return fixture_failure(fixture, "tether activation failed");
    rebuild_particle_collision_metadata();
    if (!amr_reconcile_body_registry())
        return fixture_failure(fixture, "AMR body construction failed");

    int live = 0, fine = 0, single = -1;
    for (int i = 0; i < voxel_count; ++i) {
        const Voxel *voxel = &voxels[i];
        if (!voxel->simulate) continue;
        ++live;
        fine += voxel->simulate_dofs;
        single = i;
        int expected = is_structural_cell(fixture->material, voxel->gx, side)
            ? VOXEL_TYPE_STRUCTURAL : VOXEL_TYPE_SOLID;
        if (voxel->type != expected)
            return fixture_failure(fixture, "activation changed a voxel's material");
    }
    if (live != occupied) {
        fprintf(stderr, "%s: activated %d of %d voxels\n", fixture->name, live, occupied);
        return false;
    }

    Particle *corners[2][8];
    const bool mixed = fixture->material == MIXED;
    int region_count = mixed ? 2 : 1;
    int span = mixed ? side / 2 : side;
    if (side == 1) {
        if (amrBodyCount != 0 || fine != 1)
            return fixture_failure(fixture, "expected one fine voxel");
        memcpy(corners[0], voxels[single].particles, sizeof(corners[0]));
    } else {
        if (!vgsHierarchy.adaptive || amrBodyCount != 1 || fine != 0 ||
            amrBodies[0].leaf_count != occupied || amrBodies[0].leaf_capacity != side * side * side)
            return fixture_failure(fixture, "expected one AMR body with dormant leaves");
        const AmrBody *body = &amrBodies[0];
        const VgsHierarchyNode *root = &vgsHierarchy.nodes[body->root_node];
        if (mixed) {
            if (!vgs_node_has_active_children(root) || vgs_node_constraints_enabled(root))
                return fixture_failure(fixture, "mixed body hid its material boundary");
            for (int child = 0; child < 8; ++child) {
                int id = root->children[child];
                if (id < 0 || vgs_node_has_active_children(&vgsHierarchy.nodes[id]) ||
                    !vgs_node_constraints_enabled(&vgsHierarchy.nodes[id]))
                    return fixture_failure(fixture, "homogeneous child did not coarsen");
            }
        } else if (!vgs_node_constraints_enabled(root) || vgs_node_has_active_children(root) ||
                   (fixture->cavity && root->occupancy != VGS_OCCUPANCY_PARTIAL)) {
            return fixture_failure(fixture, "expected a coarse terminal with the authored occupancy");
        }
        // Read the exterior of the actual voxels, including dormant leaves
        // embedded in a partial terminal.
        for (int region = 0; region < region_count; ++region) for (int c = 0; c < 8; ++c) {
            int x = region * span + ((c & 1) ? span - 1 : 0);
            int y = c & 2 ? span - 1 : 0;
            int z = c & 4 ? span - 1 : 0;
            int id = body->leaf_voxel_ids[(y * side + z) * side + x];
            if (id < 0) return fixture_failure(fixture, "missing exterior voxel");
            corners[region][c] = voxels[id].particles[c];
        }
    }

    // Start at rest so the fracture pass sees no deformation. An affine
    // velocity field introduces compression and shear during prediction.
    const float dt = PBD_MAX_STEP_DT / PBD_SUBSTEPS;
    const float input_strain = 0.10f;
    Vector3 center = {0.5f * side * VOXEL_SIZE,
                      (base_y + 0.5f * side) * VOXEL_SIZE,
                      0.5f * side * VOXEL_SIZE};
    for (int i = 0; i < sim_particle_count; ++i) {
        Particle *p = sim_particles[i];
        Vector3 local = v_sub(p->pos, center);
        p->vel = (Vector3){input_strain * (local.y - local.x) / (VELOCITY_DAMPING * dt), 0, 0};
    }
    const PhysicsBackendKind backend = physicsBackend.active;
    const uint64_t sync_before = gpuPhysics.sync_count;
    simulate_voxel_pbd_steps_counted(dt, 1, 1);
    if (physicsBackend.active != backend ||
        (physics_backend_is_gpu(backend) && gpuPhysics.sync_count == sync_before))
        return fixture_failure(fixture, "requested backend did not complete the step");

    for (int region = 0; region < region_count; ++region) {
        strain[region] = corner_strain(corners[region], span * VOXEL_SIZE);
        printf("%s%s compression=%.5f shear=%.5f\n", fixture->name,
               mixed ? (region == 0 ? " structural side" : " ordinary side") : "",
               strain[region].compression, strain[region].shear);
        if (!isfinite(strain[region].compression) || !isfinite(strain[region].shear))
            return fixture_failure(fixture, "nonfinite strain after the solve");
    }
    return true;
}

static bool same_strain(MaterialStrain a, MaterialStrain b)
{
    const float tolerance = 0.002f;
    return fabsf(a.compression - b.compression) < tolerance &&
           fabsf(a.shear - b.shear) < tolerance;
}

static bool more_strain(MaterialStrain a, MaterialStrain b, float ratio)
{
    return fabsf(a.compression) > ratio * fabsf(b.compression) &&
           fabsf(a.shear) > ratio * fabsf(b.shear);
}

static bool check_material_response(void)
{
    enum {
        FINE_ORDINARY, FINE_STRUCTURAL,
        SMALL_ORDINARY, SMALL_STRUCTURAL,
        FULL_ORDINARY, PARTIAL_ORDINARY, FULL_STRUCTURAL,
        PARTIAL_STRUCTURAL, MIXED_BOUNDARY
    };
    const MaterialFixture fixtures[] = {
        [FINE_ORDINARY] = {"fine ordinary", ORDINARY, 1, false},
        [FINE_STRUCTURAL] = {"fine structural", STRUCTURAL, 1, false},
        [SMALL_ORDINARY] = {"1 m ordinary", ORDINARY, 2, false},
        [SMALL_STRUCTURAL] = {"1 m structural", STRUCTURAL, 2, false},
        [PARTIAL_ORDINARY] = {"partial ordinary", ORDINARY, 4, true},
        [PARTIAL_STRUCTURAL] = {"partial structural", STRUCTURAL, 4, true},
        [FULL_ORDINARY] = {"2 m ordinary", ORDINARY, 4, false},
        [FULL_STRUCTURAL] = {"2 m structural", STRUCTURAL, 4, false},
        [MIXED_BOUNDARY] = {"mixed boundary", MIXED, 4, false},
    };
    MaterialStrain samples[sizeof(fixtures) / sizeof(fixtures[0])][2];
    bool ok = true;
    for (int i = 0; i < (int)(sizeof(fixtures) / sizeof(fixtures[0])); ++i)
        if (!sample_fixture(&fixtures[i], samples[i])) ok = false;
    if (!ok) return false;

    const MaterialStrain base = samples[FINE_ORDINARY][0];
    if (!same_strain(samples[FINE_STRUCTURAL][0], base))
        return fixture_failure(&fixtures[FINE_STRUCTURAL], "response differed from the fine baseline");
    const int solid_pairs[][2] = {
        {SMALL_ORDINARY, SMALL_STRUCTURAL}, {FULL_ORDINARY, FULL_STRUCTURAL},
    };
    for (int i = 0; i < (int)(sizeof(solid_pairs) / sizeof(solid_pairs[0])); ++i) {
        int ordinary = solid_pairs[i][0], structural = solid_pairs[i][1];
        if (!same_strain(samples[structural][0], base))
            return fixture_failure(&fixtures[structural], "coarse response differed from the fine baseline");
        if (!more_strain(samples[ordinary][0], base, 1.5f))
            return fixture_failure(&fixtures[ordinary], "coarse voxel did not soften");
    }
    if (!more_strain(samples[PARTIAL_ORDINARY][0], samples[PARTIAL_STRUCTURAL][0], 1.5f))
        return fixture_failure(&fixtures[PARTIAL_STRUCTURAL], "cavity lost the structural stiffness");
    if (!more_strain(samples[MIXED_BOUNDARY][1], samples[MIXED_BOUNDARY][0], 1.05f))
        return fixture_failure(&fixtures[MIXED_BOUNDARY], "material boundary lost the distinct responses");
    return true;
}

// Four corner columns and three rings of beams create consecutive sparse
// levels between the initial coarse terminals and the occupied fine cells.
static bool check_skeletal_refinement(int material)
{
    debug_reset_world();
    worldPeriodic = false;
    for (int y=0; y<24; ++y) for (int z=0; z<16; ++z) for (int x=0; x<16; ++x) {
        bool edgeX = x<2 || x>=14, edgeZ = z<2 || z>=14;
        bool column = edgeX && edgeZ;
        bool beam = y%8>=6 && (edgeX || edgeZ);
        if ((column || beam) && add_static_voxel_at_grid(x,y,z,WHITE,material)<0) return false;
    }
    debug_rebuild_world_state();
    if (!activate_static_voxel_for_tether(table_get_static_only(0,0,0),0,ACTIVATION_TETHER_BELIEF))
        return false;
    rebuild_particle_collision_metadata();
    if (!amr_reconcile_body_registry() || amrBodyCount!=1 || amrBodies[0].leaf_count!=960)
        return false;
    for (int i=0; i<sim_particle_count; ++i) {
        Particle *p = sim_particles[i];
        p->vel.x += 9.0f * clampf(p->pos.y/12.0f,0,1);
    }
    uint64_t sync = gpuPhysics.sync_count;
    for (int tick=1; tick<=120; ++tick) {
        simulate_voxel_pbd(PBD_MAX_STEP_DT);
        if (!sim_particle_count || physicsBackend.active!=physicsBackend.requested ||
            (physics_backend_is_gpu(physicsBackend.active) && gpuPhysics.sync_count!=sync+(uint64_t)tick)) {
            fprintf(stderr,"Skeletal material %d stopped at tick %d\n",material,tick);
            return false;
        }
        for (int i=0; i<vgsHierarchy.node_count; ++i) {
            const VgsHierarchyNode *node = &vgsHierarchy.nodes[i];
            if (node->active && node->occupancy!=VGS_OCCUPANCY_EMPTY &&
                !vgs_node_has_active_children(node) && !vgs_node_representation_active(node)) {
                fprintf(stderr,"Skeletal material %d exposed an unsupported terminal at tick %d\n",material,tick);
                return false;
            }
        }
    }
    printf("Skeletal material %d advanced 120 physics ticks\n",material);
    return true;
}

static bool check_spillway_bridge(void)
{
    gameMode = GAME_MODE_FIREFIGHT;
    useCustomMap = true;
    cmRuntime = seven_arches_map();
    if (!cmRuntime || !cm_apply(cmRuntime,false)) return false;
    int seed = table_get_static_only(0,6,28);
    if (seed < 0 || voxels[seed].type != VOXEL_TYPE_STRUCTURAL ||
        !activate_static_voxel_for_tether(seed,0,ACTIVATION_TETHER_BELIEF)) return false;

    debugTrackFractures = true;
    simulate_voxel_pbd(PBD_MAX_STEP_DT);
    int coarse = 0;
    for (int i=0; i<voxel_count; ++i) {
        const Voxel *v = &voxels[i];
        if (v->simulate && v->amr_body_id>=0 && !v->simulate_dofs &&
            v->type==VOXEL_TYPE_STRUCTURAL) ++coarse;
    }
    if (!coarse) return false;
    for (int frame=1; frame<600; ++frame) simulate_voxel_pbd(PBD_MAX_STEP_DT);

    float lowest = INFINITY, drift = 0;
    Vector3 west = {0}, east = {0};
    int deckCells = 0;
    for (int i=0; i<voxel_count; ++i) {
        const Voxel *v = &voxels[i];
        if (!v->simulate || v->orig_min_gy!=7 || v->orig_min_gz!=30) continue;
        if (!v_isfinite(v->pos)) return false;
        if (v->orig_min_gx==-7) west = v->pos;
        if (v->orig_min_gx==8) east = v->pos;
        ++deckCells;
        lowest = fminf(lowest,v->pos.y);
        drift = fmaxf(drift,hypotf(v->pos.x-(v->orig_min_gx+0.5f)*VOXEL_SIZE,
                                   v->pos.z-(v->orig_min_gz+0.5f)*VOXEL_SIZE));
    }
    float deckLength = v_length(v_sub(west,east));
    printf("Spillway bridge: %d coarse structural cells, %d deck cells, lowest %.3f m,"
           " lateral drift %.3f m, deck length %.3f m, breaks %u/%u/%u\n",coarse,deckCells,lowest,drift,deckLength,
           (unsigned)debugLeafBreaks,(unsigned)debugFaceBreaks,(unsigned)debugParentBreaks);
    return physicsBackend.active==physicsBackend.requested && deckCells==16 &&
           lowest >= 3.25f && fabsf(deckLength-15*VOXEL_SIZE) <= 0.25f &&
           !debugLeafBreaks && !debugFaceBreaks && !debugParentBreaks;
}

static bool check_welded_regroup(void)
{
    debug_reset_world();
    worldPeriodic = false;
    static UnitVoxelBuffer cells;
    const int height = AMR_GAMEPLAY_GRID_SIDE + 16;
    for (int y = 0; y < height; ++y)
        for (int z = 0; z < 4; ++z)
            for (int x = 0; x < 4; ++x)
                if (!unit_voxel_buffer_push_payload(&cells, x, y, z, GRAY,
                    VOXEL_TYPE_STRUCTURAL, false, -1, 0, 0)) return false;
    if (emit_unit_voxels_from_units(&cells, false, true, -1) != height * 16) return false;
    debug_rebuild_world_state();
    for (int pass = 0; pass < 2; ++pass) {
        if (!amr_reconcile_body_registry() || amrBodyCount < 2) return false;
        int seam_faces = 0;
        for (int i = 0; i < voxel_count; ++i) {
            Voxel *v = &voxels[i];
            if (v->amr_body_id < 0) return false;
            for (int f = 0; f < 6; ++f) {
                int j = v->glued_neighbors[f];
                if (j <= i || !v->glued_faces[f] || voxels[j].amr_body_id == v->amr_body_id) continue;
                int shared = 0;
                for (int c = 0; c < 8; ++c)
                    for (int k = 0; k < 8; ++k)
                        shared += v->particles[c] == voxels[j].particles[k];
                if (shared != 4) return false;
                ++seam_faces;
            }
        }
        if (!seam_faces) return false;
        if (!pass)
            for (int i = 0; i < amrBodyCount; ++i) amr_retire_body(i);
    }
    return true;
}

int main(int argc, char **argv)
{
    if (!parse_physics_arguments(argc, argv)) return 1;
    if (physicsBackend.requested == PHYSICS_BACKEND_AUTO)
        physicsBackend.requested = PHYSICS_BACKEND_CPU_ST;
    bool spillway = false;
    for (int i=1; i<argc; ++i) if (!strcmp(argv[i],"--spillway-load")) spillway = true;
    if (!spillway) amrMinGroup = 8;
    SetTraceLogLevel(LOG_ERROR);
    SetConfigFlags(FLAG_WINDOW_HIDDEN);
    InitWindow(120, 80, "AMR structural material regression");
    init_pbd_thread_pool();
    bool ok = initialize_physics_backend() &&
              physicsBackend.active == physicsBackend.requested &&
              (spillway ? check_spillway_bridge() : check_material_response());
    if (ok && !spillway)
        ok = check_skeletal_refinement(VOXEL_TYPE_SOLID) && check_skeletal_refinement(VOXEL_TYPE_STRUCTURAL);
    if (ok && !spillway) ok = check_welded_regroup();
    gpu_physics_shutdown();
    shutdown_pbd_thread_pool();
    CloseWindow();
    return ok ? 0 : 1;
}
