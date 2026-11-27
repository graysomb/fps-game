#include "net_protocol.h"

#include <assert.h>

int main(void) {
    uint8_t packet[128];
    NetInputCommand input = {
        .sequence = 0x12345678u,
        .client_tick = 91u,
        .move_x = -1234,
        .move_y = 32767,
        .look_x = 222,
        .look_y = -333,
        .held = NET_INPUT_TETHER,
        .pressed = NET_INPUT_PREP_LEFT | NET_INPUT_PREP_RIGHT | NET_INPUT_PREP_READY | NET_INPUT_PREP_MENU | NET_INPUT_FIRE | NET_INPUT_JUMP | NET_INPUT_GRENADE | NET_INPUT_SWITCH | NET_INPUT_EQUIP | NET_INPUT_AIM | NET_INPUT_AIM_CANCEL,
        .creative_brush = 7,
        .creative_color = 4,
        .creative_pickup = 3
    };
    NetWriter writer;
    net_writer_init(&writer, packet, sizeof(packet));
    assert(net_write_header(&writer, NET_MSG_INPUT, 2, 77, 88));
    net_write_u8(&writer, 3);
    assert(net_write_input(&writer, &input));
    assert(!writer.failed);

    NetReader reader;
    NetPacketHeader header;
    NetInputCommand decoded;
    net_reader_init(&reader, packet, writer.length);
    assert(net_read_header(&reader, &header));
    assert(header.type == NET_MSG_INPUT && header.flags == 2);
    assert(header.session_id == 77 && header.server_tick == 88);
    assert(net_read_u8(&reader) == 3);
    assert(net_read_input(&reader, &decoded));
    assert(decoded.sequence == input.sequence && decoded.client_tick == input.client_tick);
    assert(decoded.move_x == input.move_x && decoded.move_y == input.move_y);
    assert(decoded.look_x == input.look_x && decoded.look_y == input.look_y);
    assert(decoded.held == input.held && decoded.pressed == input.pressed);
    assert(decoded.creative_brush == input.creative_brush);
    assert(decoded.creative_color == input.creative_color);
    assert(decoded.creative_pickup == input.creative_pickup);

    NetPlayerVisualState visual = {
        .flags = NET_PLAYER_VISUAL_MELEE | NET_PLAYER_VISUAL_TETHER |
                 NET_PLAYER_VISUAL_GOLD_TETHER,
        .melee_progress = 173,
        .shot_sequence = 0xfedcba98u,
        .shot_age_ms = 37,
        .tether_x = 1.25f,
        .tether_y = -2.5f,
        .tether_z = 9.75f
    };
    net_writer_init(&writer, packet, sizeof(packet));
    assert(net_write_player_visual(&writer, &visual));
    NetPlayerVisualState decoded_visual;
    net_reader_init(&reader, packet, writer.length);
    assert(net_read_player_visual(&reader, &decoded_visual));
    assert(decoded_visual.flags == visual.flags);
    assert(decoded_visual.melee_progress == visual.melee_progress);
    assert(decoded_visual.shot_sequence == visual.shot_sequence);
    assert(decoded_visual.shot_age_ms == visual.shot_age_ms);
    assert(decoded_visual.tether_x == visual.tether_x);
    assert(decoded_visual.tether_y == visual.tether_y);
    assert(decoded_visual.tether_z == visual.tether_z);

    net_reader_init(&reader, packet, writer.length - 1);
    assert(!net_read_player_visual(&reader, &decoded_visual));

    visual.flags=NET_PLAYER_VISUAL_TETHER;visual.tether_identity=UINT64_C(0x123456789abcdef0);
    visual.actor_target=5;visual.tether_vx=2;visual.tether_vy=-.5f;visual.tether_vz=4;visual.tether_inverse_mass=.125f;
    net_writer_init(&writer,packet,sizeof(packet));assert(net_write_player_visual(&writer,&visual));
    net_reader_init(&reader,packet,writer.length);assert(net_read_player_visual(&reader,&decoded_visual));
    assert(decoded_visual.actor_target==5 && decoded_visual.tether_identity==visual.tether_identity&&decoded_visual.tether_vx==2&&decoded_visual.tether_vy==-.5f&&decoded_visual.tether_vz==4&&decoded_visual.tether_inverse_mass==.125f);
    visual.tether_inverse_mass=-1;net_writer_init(&writer,packet,sizeof(packet));net_write_player_visual(&writer,&visual);
    net_reader_init(&reader,packet,writer.length);assert(!net_read_player_visual(&reader,&decoded_visual));visual.tether_inverse_mass=.125f;
    // Every combination has a bounded, exact wire length and rejects truncation.
    for (unsigned int flags = 0; flags < 32; ++flags) {
        visual.flags = (uint8_t)flags;
        visual.shot_age_ms = 255;
        net_writer_init(&writer, packet, sizeof(packet));
        assert(net_write_player_visual(&writer, &visual));
        assert(writer.length == 6u + ((flags & NET_PLAYER_VISUAL_MELEE) ? 1u : 0u) +
               ((flags & NET_PLAYER_VISUAL_TETHER) ? 13u : 0u) +
               (((flags & NET_PLAYER_VISUAL_TETHER) && !(flags & (NET_PLAYER_VISUAL_GOLD_TETHER | NET_PLAYER_VISUAL_DRAIN))) ? 24u : 0u));
        net_reader_init(&reader, packet, writer.length);
        assert(net_read_player_visual(&reader, &decoded_visual));
        assert(reader.offset == writer.length);
        assert(decoded_visual.shot_sequence == visual.shot_sequence);
        assert(decoded_visual.shot_age_ms == 255);
        for (size_t length = 0; length < writer.length; ++length) {
            net_reader_init(&reader, packet, length);
            assert(!net_read_player_visual(&reader, &decoded_visual));
        }
    }
    packet[0] = 0x80;
    net_reader_init(&reader, packet, writer.length);
    assert(!net_read_player_visual(&reader, &decoded_visual));
    net_writer_init(&writer, packet, 5);
    assert(!net_write_player_visual(&writer, &visual));
    const uint64_t deleted[] = { UINT64_C(7), UINT64_C(0x123456789abcdef0) };
    net_writer_init(&writer, packet, sizeof(packet));
    assert(net_write_header(&writer, NET_MSG_DYNAMIC_DELETE, 0, 77, 99));
    net_write_u16(&writer, 2);
    net_write_u64(&writer, deleted[0]);
    net_write_u64(&writer, deleted[1]);
    net_reader_init(&reader, packet, writer.length);
    assert(net_read_header(&reader, &header));
    assert(header.type == NET_MSG_DYNAMIC_DELETE && header.server_tick == 99);
    assert(net_read_u16(&reader) == 2);
    assert(net_read_u64(&reader) == deleted[0]);
    assert(net_read_u64(&reader) == deleted[1]);
    assert(!reader.failed);

    net_writer_init(&writer, packet, sizeof(packet));
    assert(net_write_header(&writer, NET_MSG_INPUT, 2, 77, 88));
    net_write_u8(&writer, 3);
    assert(net_write_input(&writer, &input));
    net_reader_init(&reader, packet, writer.length - 1);
    assert(net_read_header(&reader, &header));
    assert(net_read_u8(&reader) == 3);
    assert(!net_read_input(&reader, &decoded));

    net_writer_init(&writer, packet, sizeof(packet));
    assert(net_write_header(&writer, NET_MSG_REGENERATION, 0, 77, 88));
    net_reader_init(&reader, packet, writer.length);
    assert(net_read_header(&reader, &header) && header.type == NET_MSG_REGENERATION);
    packet[5] = (uint8_t)(FPS_NET_PROTOCOL_VERSION - 1);
    net_reader_init(&reader, packet, writer.length);
    assert(!net_read_header(&reader, &header));

    packet[5] = (uint8_t)FPS_NET_PROTOCOL_VERSION;
    packet[0] ^= 1u;
    net_reader_init(&reader, packet, writer.length);
    assert(!net_read_header(&reader, &header));
    return 0;
}
