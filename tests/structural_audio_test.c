/* Consume the same control queue as the device, at deterministic intervals.
 * Set FPS_STRUCTURAL_CAPTURE to a .wav path to audition the simulated drop. */
#define FIREFIGHT_TESTING
#define main fps_application_main
#include "../fps_ray.c"
#undef main
#include <assert.h>
bool ffTestReviveHeld[MAX_PLAYERS];

static void reset_capture(void) {
    atomic_store(&structuralRead, 0);
    atomic_store(&structuralWrite, 0);
    memset(&structuralSynth, 0, sizeof(structuralSynth));
    structuralPlaying = true;  /* No device races the test consumer. */
}

static int cube(float x, float y, float z) {
    int id = addVoxel(x,y,z,false,true,GRAY,VOXEL_TYPE_SOLID);
    assert(id >= 0);
    return id;
}

static StructuralFrame sample_shear(float x, float shear, bool rotate) {
    reset_capture();
    int id = cube(x, 2, 0);
    Voxel *v = &voxels[id];
    structural_begin(&id,1);
    for (int i = 0; i < 8; ++i) {
        Vector3 pos = v_sub(v->particles[i]->pos, v->pos);
        if (rotate) pos = (Vector3){pos.z, pos.y, -pos.x};
        pos.x += shear*pos.y;
        v->particles[i]->pos = v_add(pos,v_add(v->pos,(Vector3){1,2,3}));
    }
    structural_end(1.f/120);
    assert(atomic_load(&structuralWrite) == 1);
    StructuralFrame frame = structuralQueue[0];
    remove_voxel_index(id);
    return frame;
}

static void mechanics(void) {
    StructuralFrame quiet = sample_shear(3,0,true);
    assert(!quiet.channel[1].grit && !quiet.channel[1].motion);
    StructuralFrame near = sample_shear(3,.025f,true);
    StructuralFrame far = sample_shear(18,.025f,true);
    assert(near.channel[1].grit > far.channel[1].grit && far.channel[1].grit > 0);
    assert(near.channel[0].grit == 0);
    players[0].yaw = 180;
    StructuralFrame left = sample_shear(3,.025f,false);
    assert(left.channel[0].grit > 0 && left.channel[1].grit == 0);
    players[0].yaw = 0;
    StructuralFrame out = sample_shear(40,.025f,false);
    assert(!out.channel[0].body && !out.channel[1].body);
    worldPeriodic = true;
    players[0].pos.x = FLOOR_SIZE-1;
    StructuralFrame seam = sample_shear(-FLOOR_SIZE+1,.025f,false);
    assert(seam.channel[1].grit > 0 && seam.channel[0].grit == 0);
    worldPeriodic = false;
    players[0].pos.x = 0;

    /* Holding a deformation is quiet. Releasing the constraint excites a crack. */
    int id = cube(0,2,-2);
    voxels[id].particles[7]->pos.x += .1f;
    reset_capture();
    structural_begin(&id,1);
    structural_end(1.f/120);
    assert(structuralQueue[0].channel[0].grit == 0);
    structural_begin(&id,1);
    voxels[id].vgs_active = false;
    structural_end(1.f/120);
    assert(structuralQueue[1].channel[0].grit > 0);
    remove_voxel_index(id);
}

static void drop(void) {
    enum { ticks = 180, framesPerTick = STRUCT_RATE/60 };
    static float samples[ticks * framesPerTick * 2];
    reset_capture();
    for (int i = 0; i < 5; ++i) {
        cube(-3 + i*1.5f, 1.5f + i*.6f, -3);
    }
    rebuild_voxel_hash();
    double early = 0, total = 0;
    for (int t = 0; t < ticks; ++t) {
        simulate_voxel_pbd_steps(1.f/60,1);
        float *audio = samples + t*framesPerTick*2;
        structural_render(audio,framesPerTick);
        for (int i = 0; i < framesPerTick*2; ++i) {
            assert(isfinite(audio[i]) && fabsf(audio[i]) <= .65f);
            total += audio[i]*audio[i];
        }
        if (t == 5) early = total;
    }
    printf("%s drop energy %.5f (first 100 ms %.7f)\n",physics_backend_name(physicsBackend.active),total,early);
    assert(total > .1 && early < .001);
    if (physics_backend_is_gpu(physicsBackend.requested)) assert(physicsBackend.active == physicsBackend.requested);
    const char *path = getenv("FPS_STRUCTURAL_CAPTURE");
    if (path) {
        Wave wave = {.data=samples,.sampleSize=32,.sampleRate=STRUCT_RATE,.channels=2,.frameCount=ticks*framesPerTick};
        Wave pcm = WaveCopy(wave);
        WaveFormat(&pcm, STRUCT_RATE, 16, 2);
        assert(ExportWave(pcm,path));
        UnloadWave(pcm);
    }
    /* A starved stream must decay to exact silence. */
    float tail[STRUCT_RATE*2];
    structural_render(tail,STRUCT_RATE);
    for (int i = STRUCT_RATE; i < STRUCT_RATE*2; ++i) assert(tail[i] == 0);
}

static void sampling_budget(void) {
    int ids[STRUCT_PROBES * 2];
    float output[2 * STRUCT_RATE / 120];
    for (int i = 0; i < STRUCT_PROBES * 2; ++i)
        ids[i] = cube(i % 12, 1 + i / 12, -5);
    reset_capture();
    structuralCursor = 0;
    double start = GetTime();
    for (int tick = 0; tick < 1000; ++tick) {
        structural_begin(ids, STRUCT_PROBES * 2);
        assert(structuralCount == STRUCT_PROBES);
        assert(structuralProbes[0].index == ids[(tick % 2) * STRUCT_PROBES]);
        for (int i = 0; i < structuralCount; ++i)
            voxels[structuralProbes[i].index].particles[7]->pos.y += tick % 4 < 2 ? .005f : -.005f;
        structural_end(1.f / 120);
        structural_render(output,STRUCT_RATE/120);
    }
    printf("Capture and stereo synthesis at %d probes: %.1f us/substep\n", STRUCT_PROBES,
           1000 * (GetTime() - start));
}

int main(int argc, char **argv) {
    assert(parse_physics_arguments(argc,argv));
    SetConfigFlags(FLAG_WINDOW_HIDDEN);
    InitWindow(320,240,"Structural audio regression");
    init_pbd_thread_pool();
    assert(initialize_physics_backend());
    clear_world_voxels();
    init_static_hash();
    gameState = GAME_STATE_PLAYING;
    activePlayers = 1;
    playerInput[0] = INPUT_TYPE_KEYBOARD;
    players[0].pos = (Vector3){0,2,0};
    structural_configure_filters();
    mechanics();
    drop();
    sampling_budget();
    structuralPlaying = false;
    clear_world_voxels();
    shutdown_pbd_thread_pool();
    gpu_physics_shutdown();
    CloseWindow();
}
