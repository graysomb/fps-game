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

static bool check_spillway_bridge(void)
{
    gameMode = GAME_MODE_FIREFIGHT;
    useCustomMap = true;
    cmRuntime = seven_arches_map();
    if (!cmRuntime || !cm_apply(cmRuntime,false)) return false;
    static uint64_t fixedIdentity[MAX_VOXELS];
    int fixedCount = 0;
    for (int i=0; i<cmRuntime->count; ++i) {
        const CmCell *c = &cmRuntime->cells[i];
        if (c->material != VOXEL_TYPE_BEDROCK) continue;
        int id = table_get_static_only(c->x,c->y,c->z);
        if (id < 0) return false;
        fixedIdentity[i] = voxels[id].identity;
        ++fixedCount;
    }
    struct { const char *name; int x,y,z; bool movable; } probes[] = {
        {"dam outlet pier",9,20,55,false}, {"crest rib",0,18,-16,false},
        {"lower deck",0,7,30,false}, {"east bridge pile",18,3,30,false},
        {"west gallery floor",-30,7,5,false}, {"spawn court",-42,19,-26,false},
        {"service landing",0,6,22,true}, {"service railing",21,9,26,true},
        {"crest parapet",5,20,-18,true}, {"dam outlet lip",0,13,48,true}
    };
    debugTrackFractures = true;
    for (size_t i=0; i<sizeof(probes)/sizeof(*probes); ++i) {
        int x=probes[i].x, y=probes[i].y, z=probes[i].z;
        int id = table_get_static_only(x,y,z);
        if (id<0) { fprintf(stderr,"Missing %s\n",probes[i].name); return false; }
        bool woke = activate_static_voxel_for_tether(id,0,ACTIVATION_TETHER_BELIEF);
        printf("%s: %s\n",probes[i].name,woke ? "activated" : "fixed");
        if (woke != probes[i].movable) return false;
        if (!woke) {
            if (rip_single_static_voxel(id,0)>=0 || activate_static_voxel_to_dynamic(id,0)>=0)
                return false;
            remove_static_voxels_in_region_recycle(x,x,y,y,z,z);
            activate_static_voxels_near_region(x,x,y,y,z,z,0);
        }
    }
    // A charge at the dam cuts its facing; a gravity field scans the lower crossing.
    enemy_blast_terrain((EnemyCharge){.owner=0,.pos={4.75f,10.25f,27.75f}});
    GravityField field = {.owner=0,.pos={0.25f,3.75f,15.25f},.age=1};
    while (field.cursor<25*25*25 && field.activated<256) {
        int budget=32;
        ex_gravity_activate(&field,&budget);
    }
    simulate_voxel_pbd(PBD_MAX_STEP_DT);
    int coarse = 0;
    for (int i=0; i<voxel_count; ++i) {
        const Voxel *v = &voxels[i];
        if (v->simulate && v->amr_body_id>=0 && !v->simulate_dofs &&
            v->type==VOXEL_TYPE_STRUCTURAL) ++coarse;
    }
    if (!coarse) return false;
    for (int frame=1; frame<600; ++frame) simulate_voxel_pbd(PBD_MAX_STEP_DT);
    for (int i=0; i<cmRuntime->count; ++i) {
        const CmCell *c = &cmRuntime->cells[i];
        if (c->material != VOXEL_TYPE_BEDROCK) continue;
        int id = table_get_static_only(c->x,c->y,c->z);
        if (id<0 || voxels[id].identity!=fixedIdentity[i] || voxels[id].simulate || voxels[id].pendingActivation ||
            voxels[id].type!=VOXEL_TYPE_BEDROCK) return false;
    }
    printf("%d of %d map cells are bedrock and held their original positions and identities for ten seconds;"
           " %d moving cells used coarse AMR. Moving material breaks %u/%u/%u\n",
           fixedCount,cmRuntime->count,coarse,(unsigned)debugLeafBreaks,(unsigned)debugFaceBreaks,(unsigned)debugParentBreaks);
    return fixedCount>0 && physicsBackend.active==physicsBackend.requested;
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
    gpu_physics_shutdown();
    shutdown_pbd_thread_pool();
    CloseWindow();
    return ok ? 0 : 1;
}
