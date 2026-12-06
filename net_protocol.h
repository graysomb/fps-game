#ifndef FPS_NET_PROTOCOL_H
#define FPS_NET_PROTOCOL_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#define FPS_NET_MAGIC 0x4650534eu /* "FPSN" */
#define FPS_NET_PROTOCOL_VERSION 44u
#define FPS_NET_DEFAULT_PORT 27015u
#define FPS_NET_DISCOVERY_PORT 27016u
#define FPS_NET_MAX_PACKET 1100u
#define FPS_NET_TICK_RATE 60u
#define FPS_NET_POSE_RATE 60u
#define FPS_NET_MAX_PLAYERS 4u

typedef enum NetMessageType {
    NET_MSG_MAP_METADATA = 60,
    NET_MSG_DISCOVER = 1,
    NET_MSG_DISCOVER_REPLY,
    NET_MSG_HELLO,
    NET_MSG_WELCOME,
    NET_MSG_REJECT,
    NET_MSG_INPUT,
    NET_MSG_PLAYER_STATE,
    NET_MSG_WORLD_BEGIN,
    NET_MSG_WORLD_STATIC,
    NET_MSG_WORLD_PICKUPS,
    NET_MSG_WORLD_END,
    NET_MSG_READY,
    NET_MSG_START,
    NET_MSG_STATIC_RESET,
    NET_MSG_DYNAMIC_POSES,
    NET_MSG_DYNAMIC_DELETE,
    NET_MSG_SESSION_STATE,
    NET_MSG_CREATIVE_ACTION,
    NET_MSG_GAME_EVENT,
    NET_MSG_GRENADES,
    NET_MSG_REGENERATION,
    NET_MSG_HOLOGRAMS,
    NET_MSG_COMBAT_UI,
    NET_MSG_CHARGES, NET_MSG_EQUIPMENT, NET_MSG_EXPANSION, NET_MSG_FIREFIGHT, NET_MSG_FIREFIGHT_RESET, NET_MSG_DUCKS, NET_MSG_VERSUS_CELEBRATION, NET_MSG_VERSUS_AIM, NET_MSG_FIREFIGHT_DEFEAT_MOVE,
    NET_MSG_STRUCTURAL_AUDIO
} NetMessageType;

typedef enum NetInputButtons {
    NET_INPUT_JUMP = 1u << 0,
    NET_INPUT_FIRE = 1u << 1,
    NET_INPUT_MELEE = 1u << 2,
    NET_INPUT_BUILD = 1u << 3,
    NET_INPUT_TETHER = 1u << 4,
    NET_INPUT_CREATIVE_PLACE = 1u << 5,
    NET_INPUT_CREATIVE_REMOVE = 1u << 6,
    NET_INPUT_CREATIVE_PICKUP = 1u << 7,
    NET_INPUT_CREATIVE_REMOVE_PICKUP = 1u << 8,
    NET_INPUT_CREATIVE_ACTIVATE = 1u << 9,
    NET_INPUT_CREATIVE_UP = 1u << 10,
    NET_INPUT_CREATIVE_DOWN = 1u << 11,
    NET_INPUT_GRENADE = 1u << 12,
    NET_INPUT_TETHER_CANCEL = 1u << 13,
    NET_INPUT_HOLOGRAM = 1u << 14,
    NET_INPUT_REVIVE = 1u << 15,
    NET_INPUT_SWITCH=1u<<16, NET_INPUT_EQUIP=1u<<17, NET_INPUT_AIM=1u<<18, NET_INPUT_AIM_CANCEL=1u<<19, NET_INPUT_BUILD_CANCEL=1u<<20, NET_INPUT_GRENADE_CYCLE=1u<<21,
    NET_INPUT_PREP_LEFT=1u<<22, NET_INPUT_PREP_RIGHT=1u<<23, NET_INPUT_PREP_READY=1u<<24, NET_INPUT_PREP_MENU=1u<<25, NET_INPUT_RAIL_SPIN=1u<<26
} NetInputButtons;

typedef struct NetPacketHeader {
    uint8_t type;
    uint8_t flags;
    uint32_t session_id;
    uint32_t server_tick;
} NetPacketHeader;

typedef struct NetInputCommand {
    uint32_t sequence;
    uint32_t client_tick;
    int16_t move_x;
    int16_t move_y;
    int16_t look_x;
    int16_t look_y;
    uint32_t held;
    uint32_t pressed;
    uint8_t creative_brush;
    uint8_t creative_color;
    uint8_t creative_pickup;
    uint8_t mouse_look;
    float aim_yaw, aim_pitch;
} NetInputCommand;

typedef enum NetPlayerVisualFlags {
    NET_PLAYER_VISUAL_MELEE = 1u << 0,
    NET_PLAYER_VISUAL_TETHER = 1u << 1,
    NET_PLAYER_VISUAL_GOLD_TETHER = 1u << 2,
    NET_PLAYER_VISUAL_POWERED_SHOT = 1u << 3,
    NET_PLAYER_VISUAL_DRAIN = 1u << 4,
    NET_PLAYER_VISUAL_DRAIN_IDLE = 1u << 5,
    NET_PLAYER_VISUAL_SWORD = 1u << 6,
    NET_PLAYER_VISUAL_SWORD_REVERSE = 1u << 7
} NetPlayerVisualFlags;

/* Optional bit in the existing player-state flags byte; no payload change. */
#define NET_PLAYER_STATE_GOLD_TETHER_CHARGED (1u << 2)
#define NET_PLAYER_STATE_GRAPPLE_CARRY (1u << 3)

typedef struct NetPlayerVisualState {
    uint8_t flags;
    uint8_t melee_progress;
    uint32_t shot_sequence;
    uint8_t shot_age_ms; /* 255 = no recent successful shot */
    float tether_x;
    float tether_y;
    float tether_z;
    uint8_t actor_target;
    uint64_t tether_identity;
    float tether_vx,tether_vy,tether_vz,tether_inverse_mass;
} NetPlayerVisualState;

typedef struct NetWriter {
    uint8_t *data;
    size_t capacity;
    size_t length;
    bool failed;
} NetWriter;

typedef struct NetReader {
    const uint8_t *data;
    size_t length;
    size_t offset;
    bool failed;
} NetReader;

void net_writer_init(NetWriter *writer, uint8_t *data, size_t capacity);
void net_reader_init(NetReader *reader, const uint8_t *data, size_t length);
bool net_write_header(NetWriter *writer, NetMessageType type, uint8_t flags,
                      uint32_t session_id, uint32_t server_tick);
bool net_read_header(NetReader *reader, NetPacketHeader *header);

void net_write_u8(NetWriter *writer, uint8_t value);
void net_write_u16(NetWriter *writer, uint16_t value);
void net_write_u32(NetWriter *writer, uint32_t value);
void net_write_u64(NetWriter *writer, uint64_t value);
void net_write_i16(NetWriter *writer, int16_t value);
void net_write_i32(NetWriter *writer, int32_t value);
void net_write_f32(NetWriter *writer, float value);
void net_write_bytes(NetWriter *writer, const void *data, size_t length);

uint8_t net_read_u8(NetReader *reader);
uint16_t net_read_u16(NetReader *reader);
uint32_t net_read_u32(NetReader *reader);
uint64_t net_read_u64(NetReader *reader);
int16_t net_read_i16(NetReader *reader);
int32_t net_read_i32(NetReader *reader);
float net_read_f32(NetReader *reader);
void net_read_bytes(NetReader *reader, void *data, size_t length);

bool net_write_input(NetWriter *writer, const NetInputCommand *command);
bool net_read_input(NetReader *reader, NetInputCommand *command);
bool net_write_player_visual(NetWriter *writer, const NetPlayerVisualState *state);
bool net_read_player_visual(NetReader *reader, NetPlayerVisualState *state);

#endif
