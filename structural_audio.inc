/* Mechanical audio. Only the simulation thread touches probes or world state.
 * The stream consumes short, stereo control frames in simulation-time order. */
#define STRUCT_RATE 24000
#define STRUCT_PROBES 96
#define STRUCT_SCAN_LIMIT 512
#define STRUCT_QUEUE 16
#define STRUCT_RANGE 32.0f

typedef struct {
    float motion, body, grit;
} StructuralDrive;

typedef struct {
    StructuralDrive channel[2];
    int samples;
} StructuralFrame;

typedef struct {
    int index;
    uint64_t identity;
    float strain[16], gain[2];
    Vector3 velocity;
    uint8_t listeners;
    bool glued;
} StructuralProbe;

static StructuralProbe structuralProbes[STRUCT_PROBES];
static int structuralCount, structuralCursor;
static AudioStream structuralStream;
static bool structuralReady, structuralPlaying;
static StructuralFrame structuralQueue[STRUCT_QUEUE];
static atomic_uint structuralRead, structuralWrite;

static struct {
    StructuralDrive level[2], slope[2];
    float history[2][3][2], dc[2];
    int remaining, tail;
    uint32_t noise;
} structuralSynth;
static float structuralPole[3], structuralDecay[3], structuralInput[3];

static void structural_configure_filters(void) {
    /* Broad, damped modes for body movement, knocks and surface chatter. */
    const float hz[] = {94, 337, 1181}, decaySeconds[] = {.034f, .015f, .005f};
    for (int i = 0; i < 3; ++i) {
        float r = expf(-1.0f / (STRUCT_RATE * decaySeconds[i]));
        float angle = 2 * PI * hz[i] / STRUCT_RATE;
        structuralPole[i] = 2 * r * cosf(angle);
        structuralDecay[i] = r * r;
        structuralInput[i] = sinf(angle) * sqrtf(1 - r * r);
    }
}

static void structural_publish(StructuralFrame frame) {
    unsigned w = atomic_load_explicit(&structuralWrite, memory_order_relaxed);
    unsigned r = atomic_load_explicit(&structuralRead, memory_order_acquire);
    if (w - r >= STRUCT_QUEUE) return;
    structuralQueue[w % STRUCT_QUEUE] = frame;
    atomic_store_explicit(&structuralWrite, w + 1, memory_order_release);
}

static bool structural_next_frame(void) {
    unsigned r = atomic_load_explicit(&structuralRead, memory_order_relaxed);
    unsigned w = atomic_load_explicit(&structuralWrite, memory_order_acquire);
    /* On starvation, release the last drive over 5 ms and let the modes decay. */
    StructuralFrame frame = {.samples = STRUCT_RATE / 200};
    if (r != w) {
        /* Catch-up GPU batches span several ticks. Keep at most 100 ms of
         * queued history, always retaining the newest complete frame. */
        unsigned first = w - 1;
        int duration = structuralQueue[first % STRUCT_QUEUE].samples;
        while (first != r) {
            int older = structuralQueue[(first - 1) % STRUCT_QUEUE].samples;
            if (duration + older > STRUCT_RATE / 10) break;
            duration += older;
            --first;
        }
        r = first;
        frame = structuralQueue[r % STRUCT_QUEUE];
        atomic_store_explicit(&structuralRead, r + 1, memory_order_release);
    } else if (structuralSynth.tail == 0) {
        return false;
    }
    for (int c = 0; c < 2; ++c) {
        StructuralDrive target = frame.channel[c], old = structuralSynth.level[c];
        float inv = 1.f / frame.samples;
        structuralSynth.slope[c] = (StructuralDrive){
            (target.motion-old.motion)*inv, (target.body-old.body)*inv, (target.grit-old.grit)*inv
        };
        if (target.body || target.grit || target.motion)
            structuralSynth.tail = frame.samples + STRUCT_RATE / 3;
    }
    structuralSynth.remaining = frame.samples;
    return true;
}

static void structural_render(void *buffer, unsigned frames) {
    float *out = buffer;
    while (frames) {
        if (!structuralSynth.remaining && !structural_next_frame()) {
            memset(out, 0, frames * 2 * sizeof(*out));
            return;
        }
        unsigned count = (unsigned)structuralSynth.remaining;
        if (count > frames) count = frames;
        structuralSynth.remaining -= (int)count;
        frames -= count;
        if (!structuralSynth.tail) {
            memset(out, 0, count * 2 * sizeof(*out));
            out += count * 2;
            continue;
        }
        for (unsigned i = 0; i < count; ++i) {
            structuralSynth.noise = structuralSynth.noise * 1664525u + 1013904223u;
            float noise = (float)(structuralSynth.noise >> 8) / 8388608.f - 1;
            for (int c = 0; c < 2; ++c) {
                StructuralDrive *level = &structuralSynth.level[c], slope = structuralSynth.slope[c];
                level->motion += slope.motion;
                level->body += slope.body;
                level->grit += slope.grit;
                /* AC-couple signed strain rate. A constant load cannot give a DC output. */
                structuralSynth.dc[c] += .004f * (level->motion - structuralSynth.dc[c]);
                float sample = .22f * (level->motion - structuralSynth.dc[c]);
                float drive[3] = {level->body, .45f*level->body + .3f*level->grit, level->grit};
                for (int m = 0; m < 3; ++m) {
                    float *y = structuralSynth.history[c][m];
                    float next = structuralPole[m]*y[0] - structuralDecay[m]*y[1] + structuralInput[m]*noise*drive[m];
                    y[1] = y[0];
                    y[0] = next;
                    sample += next;
                }
                *out++ = .65f * sample / (1 + fabsf(sample));
            }
        }
        structuralSynth.tail -= (int)count;
        if (structuralSynth.tail <= 0) {
            uint32_t seed = structuralSynth.noise;
            memset(&structuralSynth, 0, sizeof(structuralSynth));
            structuralSynth.noise = seed;
        }
    }
}

static void structural_audio_init(void) {
    if (!IsAudioDeviceReady()) return;
    structuralStream = LoadAudioStream(STRUCT_RATE, 32, 2);
    structuralReady = IsAudioStreamValid(structuralStream);
    if (structuralReady) {
        structural_configure_filters();
        SetAudioStreamCallback(structuralStream, structural_render);
    }
}

/* Pending world-space drives per remote console, accumulated until the next
 * network tick. Nearby voxels share a source and a datagram has a hard cap. */
#define STRUCT_SOURCES 12
#define STRUCT_NET_TICKS 2
#define STRUCT_NET_RATE (FPS_NET_TICK_RATE / STRUCT_NET_TICKS)
typedef struct { Vector3 pos; StructuralDrive drive; } StructuralSource;
typedef struct { int count; StructuralSource sources[STRUCT_SOURCES]; } StructuralSources;
static StructuralSources structuralPending[MAX_PLAYERS];
static uint32_t structuralLastSend[MAX_PLAYERS];
static uint32_t structuralReceivedTick;
static bool structuralReceived;

static void structural_network_reset(void) {
    memset(structuralPending,0,sizeof(structuralPending));
    memset(structuralLastSend,0,sizeof(structuralLastSend));
    structuralReceived = false;
}

static void structural_audio_stop(void) {
    if (!structuralPlaying) return;
    StopAudioStream(structuralStream);
    structuralPlaying = false;
    atomic_store(&structuralRead, 0);
    atomic_store(&structuralWrite, 0);
    memset(&structuralSynth, 0, sizeof(structuralSynth));
    structuralCount = structuralCursor = 0;
}

static void structural_audio_update(void) {
    if (!structuralReady) return;
    bool wanted = sfxEnabled && (gameState == GAME_STATE_PLAYING || gameState == GAME_STATE_CREATIVE);
    if (wanted && !structuralPlaying) {
        PlayAudioStream(structuralStream);
        structuralPlaying = true;
    } else if (!wanted) structural_audio_stop();
}

/* Dimensionless Green strain along the twelve edges and four body diagonals.
 * Diagonals capture shear. Distances are invariant under rigid rotation.
 * Sample both ends of a committed step so slot reuse and sleep need no history. */
static bool structural_strains(const Voxel *v, float strain[16]) {
    Vector3 dim = v->rest_dimensions;
    if (dim.x <= 0 || dim.y <= 0 || dim.z <= 0) dim = (Vector3){v->rest_edge,v->rest_edge,v->rest_edge};
    if (!(dim.x > 0 && dim.y > 0 && dim.z > 0)) return false;
    for (int i = 0; i < 8; ++i) if (!v->particles[i]) return false;
    /* Corner indices differ by bit 1, 2 or 4 along x, y or z. */
    float inv[5] = {[1]=.5f/(dim.x*dim.x), [2]=.5f/(dim.y*dim.y), [4]=.5f/(dim.z*dim.z)};
    for (int e = 0; e < 12; ++e) {
        int a = voxel_edge_pairs[e][0], b = voxel_edge_pairs[e][1];
        Vector3 d = v_sub(v->particles[b]->pos, v->particles[a]->pos);
        strain[e] = inv[a^b] * v_dot(d,d) - .5f;
    }
    float diagonal = .5f/v_dot(dim,dim);
    for (int a = 0; a < 4; ++a) {
        Vector3 d = v_sub(v->particles[7-a]->pos, v->particles[a]->pos);
        strain[12+a] = diagonal * v_dot(d,d) - .5f;
    }
    return true;
}

typedef struct {
    Vector3 pos, right;
    uint8_t slot;
    bool local;
} StructuralListener;

static int structural_listeners(StructuralListener *ears, bool includeRemote) {
    int count = 0;
    for (int i = 0; i < activePlayers && i < MAX_PLAYERS; ++i) {
        bool local = net_player_is_local(i);
        if ((!local && !includeRemote) || !player_uses_rat(i) || players[i].respawn_timer > 0) continue;
        float yaw = players[i].yaw * DEG2RAD;
        ears[count++] = (StructuralListener){players[i].pos,{cosf(yaw),0,-sinf(yaw)},i,local};
    }
    return count;
}

static uint8_t structural_spatial(Vector3 pos, const StructuralListener *ears, int count, float gain[2]) {
    uint8_t audible = 0;
    float nearest = STRUCT_RANGE*STRUCT_RANGE, side = 0;
    gain[0] = gain[1] = 0;
    for (int i = 0; i < count; ++i) {
        Vector3 delta = world_delta(pos,ears[i].pos);
        float d2 = v_dot(delta,delta);
        if (!(d2 < STRUCT_RANGE*STRUCT_RANGE)) continue;
        audible |= 1u << ears[i].slot;
        if (ears[i].local && d2 < nearest) {
            nearest = d2;
            side = v_dot(delta,ears[i].right);
        }
    }
    if (nearest < STRUCT_RANGE*STRUCT_RANGE) {
        float distance = sqrtf(nearest);
        float volume = (1-nearest/(STRUCT_RANGE*STRUCT_RANGE))/(1+.22f*distance);
        float pan = Clamp(side/fmaxf(distance,.5f),-1,1);
        gain[0] = volume*sqrtf(.5f*(1-pan));
        gain[1] = volume*sqrtf(.5f*(1+pan));
    }
    return audible;
}

static bool structural_serving(void) {
    return netLobbyStarted && net_transport_connected_clients(&netTransport)>0 &&
           (gameState==GAME_STATE_PLAYING || gameState==GAME_STATE_CREATIVE);
}

static void structural_begin(const int *indices, int count) {
    structuralCount = 0;
    bool serving = structural_serving();
    if ((!structuralPlaying && !serving) || !count || netTransport.role==NET_ROLE_CLIENT) return;
    StructuralListener ears[MAX_PLAYERS];
    int listeners = structural_listeners(ears,serving);
    if (!listeners) return;
    int examined = 0, cursor = structuralCursor % count;
    while (examined < count && examined < STRUCT_SCAN_LIMIT && structuralCount < STRUCT_PROBES) {
        int id = indices[cursor++];
        if (cursor == count) cursor = 0;
        ++examined;
        const Voxel *v = &voxels[id];
        if (!voxel_is_awake_dynamic(v) || !v->vgs_active || v->type != VOXEL_TYPE_SOLID || v->isBullet) continue;
        StructuralProbe *p = &structuralProbes[structuralCount];
        p->listeners = structural_spatial(v->pos,ears,listeners,p->gain);
        if (!p->listeners || !structural_strains(v,p->strain)) continue;
        p->index = id;
        p->identity = v->identity;
        p->velocity = v->vel;
        p->glued = v->glueEligible;
        ++structuralCount;
    }
    structuralCursor = cursor;
}

static void structural_accumulate(StructuralSources *group, Vector3 pos, StructuralDrive drive, float weight) {
    int nearest = 0;
    float best = FLT_MAX;
    for (int i = 0; i < group->count; ++i) {
        Vector3 d = world_delta(group->sources[i].pos,pos);
        float d2 = v_dot(d,d);
        if (d2 < best) { nearest = i; best = d2; }
    }
    if (best > 4 && group->count < STRUCT_SOURCES) {
        nearest = group->count++;
        group->sources[nearest] = (StructuralSource){.pos=pos};
    }
    StructuralDrive *sum = &group->sources[nearest].drive;
    sum->motion += weight*drive.motion;
    sum->body += weight*drive.body*drive.body;
    sum->grit += weight*drive.grit*drive.grit;
}

static void structural_finish_frame(StructuralFrame frame) {
    for (int c = 0; c < 2; ++c) {
        StructuralDrive *drive = &frame.channel[c];
        drive->motion = Clamp(drive->motion,-1,1);
        drive->body = fminf(1.5f,sqrtf(drive->body));
        drive->grit = fminf(1.5f,sqrtf(drive->grit));
    }
    structural_publish(frame);
}

static void structural_end(float dt) {
    bool serving = structural_serving();
    if ((!structuralPlaying && !serving) || netTransport.role==NET_ROLE_CLIENT || !(dt > 0)) return;
    StructuralFrame frame = {.samples = (int)fmaxf(1, roundf(dt * STRUCT_RATE))};
    float drag = 1 - powf(VELOCITY_DAMPING, dt / (PBD_MAX_STEP_DT/PBD_SUBSTEPS));
    for (int i = 0; i < structuralCount; ++i) {
        const StructuralProbe *p = &structuralProbes[i];
        const Voxel *v = &voxels[p->index];
        float strain[16];
        if (v->identity != p->identity || !structural_strains(v,strain)) continue;
        float axial = 0, square = 0;
        for (int e = 0; e < 16; ++e) {
            float change = strain[e] - p->strain[e];
            if (e < 12) axial += change;
            square += change*change;
        }
        float rate = sqrtf(square/16)/dt;
        /* Ignore gravity and ordinary ballistic damping when estimating impacts. */
        float impact = fmaxf(0, v_length(v_sub(v->vel,p->velocity)) -
                         GRAVITY*dt - v_length(p->velocity)*drag);
        bool fractured = !v->vgs_active || (p->glued && !v->glueEligible);
        if (!isfinite(rate) || !isfinite(axial) || !isfinite(impact)) continue;
        rate = fmaxf(0,rate-.02f);
        impact = fmaxf(0,impact-.12f);
        if (!rate && !impact && !fractured) continue;
        float strength = fminf(1, .21f*rate + .13f*impact);
        float extent = fmaxf(v->rest_edge,fmaxf(v->rest_dimensions.x,fmaxf(v->rest_dimensions.y,v->rest_dimensions.z)));
        float brightness = Clamp(.45f*VOXEL_SIZE/extent + (v->reinforced?.2f:0),.12f,.85f);
        float body = strength*(1-brightness), grit = strength*brightness + (fractured?.48f:0);
        float motion = Clamp(axial/(12*dt),-2,2);
        if (serving) {
            for (int peer=1; peer<MAX_PLAYERS; ++peer) {
                if (netTransport.peers[peer].welcomed && (netPeerPlayerMask[peer] & p->listeners))
                    structural_accumulate(&structuralPending[peer],v->pos,(StructuralDrive){motion,body,grit},
                                          fminf(1,dt*STRUCT_NET_RATE));
            }
        }
        for (int c = 0; c < 2; ++c) {
            float g = p->gain[c];
            frame.channel[c].motion += motion*g;
            frame.channel[c].body += body*body*g*g;
            frame.channel[c].grit += grit*grit*g*g;
        }
    }
    if (structuralPlaying) structural_finish_frame(frame);
}

static void structural_send_pending(void) {
    for (int peer=1; peer<MAX_PLAYERS; ++peer) {
        StructuralSources *group = &structuralPending[peer];
        if (!group->count || netServerTick-structuralLastSend[peer]<STRUCT_NET_TICKS) continue;
        bool onset = netServerTick-structuralLastSend[peer] > 2*STRUCT_NET_TICKS;
        structuralLastSend[peer] = netServerTick;
        uint8_t packet[FPS_NET_MAX_PACKET];
        NetWriter w;
        net_writer_init(&w,packet,sizeof(packet));
        net_write_header(&w,NET_MSG_STRUCTURAL_AUDIO,0,netTransport.session_id,netServerTick);
        net_write_u8(&w,group->count);
        for (int i=0; i<group->count; ++i) {
            StructuralSource s = group->sources[i];
            net_write_f32(&w,s.pos.x);
            net_write_f32(&w,s.pos.y);
            net_write_f32(&w,s.pos.z);
            net_write_f32(&w,Clamp(s.drive.motion,-64,64));
            net_write_f32(&w,fminf(64,s.drive.body));
            net_write_f32(&w,fminf(64,s.drive.grit));
        }
        /* Send the first crack immediately, before a release can queue a large
         * world refresh. Subsequent controls supersede one another. */
        if (structural_serving() && netTransport.peers[peer].welcomed)
            net_transport_send(&netTransport,peer,onset ? FPS_NET_CHANNEL_INPUT : FPS_NET_CHANNEL_SNAPSHOT,packet,w.length,onset);
        group->count = 0;
    }
}

static void structural_receive(NetReader *r, uint32_t tick) {
    if (!structuralPlaying || !sfxEnabled || (structuralReceived && (int32_t)(tick-structuralReceivedTick)<=0)) return;
    /* Discard delayed audio once a newer player snapshot establishes that
     * the event is over. Each update is independently decodable. */
    if ((int32_t)(netServerTick-tick) > (int)FPS_NET_TICK_RATE/5) return;
    unsigned count = net_read_u8(r);
    if (!count || count>STRUCT_SOURCES || r->length-r->offset != count*24u) return;
    StructuralListener ears[MAX_PLAYERS];
    int listeners = structural_listeners(ears,false);
    StructuralFrame frame = {.samples=STRUCT_RATE/STRUCT_NET_RATE};
    for (unsigned i=0; i<count; ++i) {
        Vector3 pos;
        pos.x=net_read_f32(r);
        pos.y=net_read_f32(r);
        pos.z=net_read_f32(r);
        float motion=net_read_f32(r);
        float body=net_read_f32(r);
        float grit=net_read_f32(r);
        if (!v_isfinite(pos) || !(fabsf(motion)<=64 && body>=0 && body<=64 && grit>=0 && grit<=64)) return;
        float gain[2];
        structural_spatial(pos,ears,listeners,gain);
        for (int c=0; c<2; ++c) {
            float g=gain[c];
            frame.channel[c].motion += motion*g;
            frame.channel[c].body += body*g*g;
            frame.channel[c].grit += grit*g*g;
        }
    }
    if (r->failed) return;
    structuralReceivedTick=tick;
    structuralReceived=true;
    structural_finish_frame(frame);
}
