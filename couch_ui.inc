/* Offline couch shell. LAN keeps its existing UI and four-seat protocol. */
static bool couchLobby=false, couchAdvanced=false, couchSettings=false;
static bool couchFirefightMenu=false;
static bool couchFirefightHostError=false;
static bool couchReady[MAX_PLAYERS];
static int couchSelection=0, couchSettingSeat=0, couchSettingRow=0;
static float couchNavDelay=0;

enum {
    FF_LOBBY_MODE, FF_LOBBY_MAP, FF_LOBBY_CHECKPOINTS,
    FF_LOBBY_HOST, FF_LOBBY_READY, FF_LOBBY_BACK, FF_LOBBY_ROW_COUNT
};

static void couch_load_settings(void) {ct_load();}
static bool couch_button(int seat, int button) {
    return seat>=0 && seat<MAX_PLAYERS && multiplayerPlayerInput[seat]==INPUT_TYPE_GAMEPAD &&
        IsGamepadAvailable(seat_device(seat)) && IsGamepadButtonPressed(seat_device(seat),button);
}
/* Menu ownership is independent of gameplay seats and survives hot-plugging. */
static int couchMenuDevice=-1;
static int couch_menu_device(void) {
    if(couchMenuDevice>=0 && IsGamepadAvailable(couchMenuDevice)) return couchMenuDevice;
    couchMenuDevice=-1;couchNavDelay=0;
    for(int d=0;d<4;d++) if(IsGamepadAvailable(d)){couchMenuDevice=d;break;}
    return couchMenuDevice;
}
static bool couch_menu_button(int button) {int d=couch_menu_device();return d>=0 && IsGamepadButtonPressed(d,button);}
static bool couch_confirm(void) { return couch_menu_device()<0?IsKeyPressed(KEY_ENTER):couch_menu_button(GAMEPAD_BUTTON_RIGHT_FACE_DOWN); }
static bool couch_back(void) { return couch_menu_device()<0?IsKeyPressed(KEY_ESCAPE):couch_menu_button(GAMEPAD_BUTTON_RIGHT_FACE_RIGHT); }
static int couch_axis(bool horizontal) {
    int d=couch_menu_device();
    if(d<0) {
        if(IsKeyPressed(horizontal?KEY_LEFT:KEY_UP)) return -1;
        if(IsKeyPressed(horizontal?KEY_RIGHT:KEY_DOWN)) return 1;
        return 0;
    }
    if(IsGamepadButtonPressed(d,horizontal?GAMEPAD_BUTTON_LEFT_FACE_LEFT:GAMEPAD_BUTTON_LEFT_FACE_UP)) return -1;
    if(IsGamepadButtonPressed(d,horizontal?GAMEPAD_BUTTON_LEFT_FACE_RIGHT:GAMEPAD_BUTTON_LEFT_FACE_DOWN)) return 1;
    float a=GetGamepadAxisMovement(d,horizontal?GAMEPAD_AXIS_LEFT_X:GAMEPAD_AXIS_LEFT_Y);
    if(fabsf(a)>.6f && couchNavDelay<=0) {couchNavDelay=.2f;return a<0?-1:1;}
    return 0;
}
static void couch_title(const char *title) {
    ClearBackground((Color){16,21,30,255});
    DrawText(title,48,40,36,RAYWHITE);
}
static void couch_row(int row,const char *label,bool selected) {
    int y=116+row*48;
    if(selected) DrawRectangle(40,y-6,(gameState==GAME_STATE_MENU && !couchLobby && !couchSettings && !couchAdvanced && !couchFirefightMenu?GetScreenWidth()/2-64:GetScreenWidth()-80),42,(Color){40,77,94,255});
    DrawText(label,56,y,24,selected?GOLD:LIGHTGRAY);
}
static void couch_begin_lobby(bool practice) {
    couchFirefightMenu=false;
    enemyLab=false;
    if(gameMode==GAME_MODE_DEATHMATCH) {currentWorldType=WORLD_TYPE_CROSSCUT;useCustomMap=false;}
    firefightPractice=practice;
    couchLobby=true;
    couchSelection=gameMode==GAME_MODE_FIREFIGHT && !practice ? FF_LOBBY_READY : 0;
    couchFirefightHostError=false;
    multiplayerActivePlayers=1;
    int device=couch_menu_device();
    multiplayerPlayerInput[0]=device>=0?INPUT_TYPE_GAMEPAD:INPUT_TYPE_KEYBOARD;
    if(device>=0)localSeats[0].device=device;
    memset(couchReady,0,sizeof(couchReady));
}
static void couch_launch(void) {
    if(firefightPractice) multiplayerActivePlayers=1;
    if(gameMode==GAME_MODE_FIREFIGHT && (firefightFoundry||firefightPractice) && !cmSelectedPath[0]) useCustomMap=false;
    if(useCustomMap&&cmSelectedPath[0]&&!ce_validate_selected(gameMode==GAME_MODE_FIREFIGHT)){memset(couchReady,0,sizeof(couchReady));return;}
    fp_start_new_game(); gameState=GAME_STATE_PLAYING; couchLobby=false;
}
static void couch_firefight_options(void) {
    couchFirefightMenu=true;couchLobby=false;fpSaveWave=-1;
    couchSelection=fp_save_available()?0:1;
}
static void couch_draw_firefight_options(bool available) {
    couch_title("FIREFIGHT");
    couch_row(0,available?TextFormat("Continue - Wave %d (%d player%s)",fpSaveWave,fpSaveHumans,fpSaveHumans==1?"":"s"):"Continue - No saved game",couchSelection==0 && available);
    couch_row(1,"New Game",couchSelection==1);
    couch_row(2,"Back",couchSelection==2);
    DrawText("Continue restarts the saved wave with its equipment and upgrades.",48,290,20,LIGHTGRAY);
    DrawText("Progress saves at each wave start. New Game replaces your saved run.",48,320,20,LIGHTGRAY);
    DrawText("Reconnect the saved players' controllers before continuing.",48,350,18,LIGHTGRAY);
    if(fpSaveError)DrawText(fpSaveError,48,390,18,ORANGE);
    DrawText(couch_menu_device()<0?"Arrows: select | Enter: confirm | Esc: back":"D-pad: select | A: confirm | B: back",48,450,20,LIGHTGRAY);
}
static void couch_return_to_lobby(void) {
    gameState=GAME_STATE_MENU;memset(couchReady,0,sizeof(couchReady));
    if(fp_active())couch_firefight_options();else couchLobby=true;
}

static void couch_join_lobby_seats(void) {
    if (firefightPractice) return;
    for (int device=0; device<MAX_PLAYERS && multiplayerActivePlayers<MAX_PLAYERS; ++device) {
        if (!IsGamepadAvailable(device) || !IsGamepadButtonPressed(device,GAMEPAD_BUTTON_MIDDLE_RIGHT)) continue;
        bool used=false;
        for (int seat=0; seat<multiplayerActivePlayers; ++seat) {
            if (multiplayerPlayerInput[seat]==INPUT_TYPE_GAMEPAD && seat_device(seat)==device) used=true;
        }
        if (!used) {
            int seat=multiplayerActivePlayers++;
            multiplayerPlayerInput[seat]=INPUT_TYPE_GAMEPAD;
            localSeats[seat].device=device;
            couchReady[seat]=false;
        }
    }
    if (multiplayerActivePlayers<2 && IsKeyPressed(KEY_K)) {
        int seat=multiplayerActivePlayers++;
        multiplayerPlayerInput[seat]=INPUT_TYPE_KEYBOARD;
        couchReady[seat]=false;
    }
}

static void couch_remove_lobby_seat(int seat) {
    --multiplayerActivePlayers;
    for (int i=seat; i<multiplayerActivePlayers; ++i) {
        multiplayerPlayerInput[i]=multiplayerPlayerInput[i+1];
        localSeats[i]=localSeats[i+1];
        couchReady[i]=false;
    }
    couchReady[multiplayerActivePlayers]=false;
}

static void couch_lobby_text(const char *text, int x, int y, int font, int width, Color color) {
    if (MeasureText(text,font)<=width) {
        DrawText(text,x,y,font,color);
        return;
    }
    char shortened[sizeof(cmError)];
    size_t end=strlen(text);
    if (end>sizeof(shortened)-3) end=sizeof(shortened)-3;
    while (end>0) {
        do { --end; } while (end>0 && ((unsigned char)text[end]&0xC0)==0x80);
        memcpy(shortened,text,end);
        memcpy(shortened+end,"...",4);
        if (MeasureText(shortened,font)<=width) {
            DrawText(shortened,x,y,font,color);
            return;
        }
    }
}

static void couch_draw_firefight_lobby(int device, int menuSeat) {
    int width=GetScreenWidth(), height=GetScreenHeight();
    bool compact=height<500 || width<800;
    int margin=compact?20:48, top=compact?64:116, rowHeight=compact?30:48;
    int font=compact?16:24, detail=compact?14:18;
    int rosterWidth=(width-3*margin)/3, menuWidth=width-3*margin-rosterWidth;
    int rosterX=2*margin+menuWidth;
    const char *map=useCustomMap && cmRuntime ? cmRuntime->name : "Foundry Holdout";
    const char *labels[FF_LOBBY_ROW_COUNT]={
        firefightEndless?"Mode  Endless Survival":"Mode  Twelve-wave Firefight",
        TextFormat("Map  %s",map),
        firefightCheckpoints?"Checkpoints  On":"Checkpoints  Off",
        "Host LAN",
        menuSeat<0?"Ready  Menu device has no seat":TextFormat("%s  P%d",couchReady[menuSeat]?"Unready":"Ready",menuSeat+1),
        "Back"
    };

    BeginDrawing();
    ClearBackground((Color){16,21,30,255});
    DrawText("FIREFIGHT LOBBY",margin,compact?20:40,compact?24:36,RAYWHITE);
    for (int row=0; row<FF_LOBBY_ROW_COUNT; ++row) {
        int y=top+row*rowHeight;
        bool selected=row==couchSelection;
        if (selected) DrawRectangle(margin,y,menuWidth,rowHeight-4,(Color){40,77,94,255});
        couch_lobby_text(labels[row],margin+8,y+(rowHeight-font-4)/2,font,menuWidth-16,selected?GOLD:LIGHTGRAY);
    }
    DrawText("Players",rosterX,top+4,font,RAYWHITE);
    int rosterTop=top+(compact?32:48), seatHeight=compact?37:48;
    for (int seat=0; seat<multiplayerActivePlayers; ++seat) {
        bool pad=multiplayerPlayerInput[seat]==INPUT_TYPE_GAMEPAD;
        bool seatConnected=!pad || IsGamepadAvailable(seat_device(seat));
        int y=rosterTop+seat*seatHeight;
        const char *label=pad?TextFormat("P%d  Controller %d",seat+1,seat_device(seat)+1):TextFormat("P%d  Keyboard",seat+1);
        DrawText(label,rosterX,y,detail,LIGHTGRAY);
        DrawText(!seatConnected?"Disconnected":couchReady[seat]?"Ready":"Not ready",
                 rosterX,y+detail,detail,!seatConnected?ORANGE:couchReady[seat]?GOLD:LIGHTGRAY);
    }
    int footer=top+FF_LOBBY_ROW_COUNT*rowHeight+6;
    const char *controls=device<0?"Keyboard: Up/Down select  |  Enter confirm  |  Esc back":
                                 TextFormat("Controller %d: D-pad / stick select  |  A confirm  |  B back",device+1);
    DrawText(controls,margin,footer,detail,RAYWHITE);
    DrawText("Join: Start / K  |  Other players ready: A / Enter (P1) / Right Shift (P2)",margin,footer+detail+6,detail,LIGHTGRAY);
    const char *error=couchSelection==FF_LOBBY_HOST && couchFirefightHostError ? (netTransport.last_error[0]?netTransport.last_error:"Unable to host LAN") :
                      useCustomMap ? cmError : "";
    couch_lobby_text(error,margin,footer+2*(detail+6),detail,width-2*margin,ORANGE);
    EndDrawing();
}

static bool couch_firefight_lobby_frame(bool confirm, bool back) {
    int device=couch_menu_device();
    couchSelection=(couchSelection+couch_axis(false)+FF_LOBBY_ROW_COUNT)%FF_LOBBY_ROW_COUNT;
    if (back || (confirm && couchSelection==FF_LOBBY_BACK)) {
        memset(couchReady,0,sizeof(couchReady));
        couch_firefight_options();
        couchSelection=1;
        return true;
    }

    couch_join_lobby_seats();
    int menuSeat=-1;
    bool removedSeat=false;
    for (int seat=0; seat<multiplayerActivePlayers; ++seat) {
        bool pad=multiplayerPlayerInput[seat]==INPUT_TYPE_GAMEPAD;
        bool ownsMenu=pad ? seat_device(seat)==device : device<0;
        bool leave=pad ? !ownsMenu && couch_button(seat,GAMEPAD_BUTTON_RIGHT_FACE_RIGHT) : IsKeyPressed(KEY_BACKSPACE);
        if (seat>0 && leave && !removedSeat) {
            couch_remove_lobby_seat(seat);
            --seat;
            removedSeat=true;
            continue;
        }
        if (ownsMenu && menuSeat<0) menuSeat=seat;
        if (pad && !IsGamepadAvailable(seat_device(seat))) couchReady[seat]=false;
    }

    int action=confirm ? couchSelection : FF_LOBBY_ROW_COUNT;
    if (!confirm) {
        if (device<0 ? IsKeyPressed(KEY_TAB) : couch_menu_button(GAMEPAD_BUTTON_RIGHT_FACE_UP)) action=FF_LOBBY_MAP;
        else if (device<0 ? IsKeyPressed(KEY_C) : couch_menu_button(GAMEPAD_BUTTON_RIGHT_FACE_LEFT)) action=FF_LOBBY_CHECKPOINTS;
        else if (device<0 && IsKeyPressed(KEY_H)) action=FF_LOBBY_HOST;
        else if ((couchSelection==FF_LOBBY_MODE || couchSelection==FF_LOBBY_CHECKPOINTS) && couch_axis(true)) action=couchSelection;
    }

    switch (action) {
        case FF_LOBBY_MODE:
            firefightEndless=!firefightEndless;
            firefightFoundry=true;
            memset(couchReady,0,sizeof(couchReady));
            break;
        case FF_LOBBY_CHECKPOINTS:
            firefightCheckpoints=!firefightCheckpoints;
            memset(couchReady,0,sizeof(couchReady));
            break;
        case FF_LOBBY_MAP:
            couchSelection=FF_LOBBY_MAP;
            memset(couchReady,0,sizeof(couchReady));
            ce_library(true);
            return true;
        case FF_LOBBY_HOST:
            couchSelection=FF_LOBBY_HOST;
            netTransport.last_error[0]=0;
            couchFirefightHostError=!net_transport_host(&netTransport,netRequestedPort);
            if (!couchFirefightHostError) {
                netRequestedRole=NET_ROLE_HOST;
                netRequestedCreative=false;
                netRequestedLocalPlayers=multiplayerActivePlayers;
                net_set_host_local_players(multiplayerActivePlayers);
                netLobbyStarted=false;
                couchLobby=false;
                gameState=GAME_STATE_LOBBY;
                return true;
            }
            break;
        default: {
            bool allReady=!removedSeat;
            for (int seat=0; seat<multiplayerActivePlayers; ++seat) {
                bool pad=multiplayerPlayerInput[seat]==INPUT_TYPE_GAMEPAD;
                bool ready=seat==menuSeat && action==FF_LOBBY_READY;
                if (pad && seat!=menuSeat) ready=couch_button(seat,GAMEPAD_BUTTON_RIGHT_FACE_DOWN);
                if (!pad && (seat>0 || seat!=menuSeat)) ready|=IsKeyPressed(seat==0?KEY_ENTER:KEY_RIGHT_SHIFT);
                if (ready) couchReady[seat]=!couchReady[seat];
                allReady &= couchReady[seat];
            }
            if (allReady) {
                couch_launch();
                if (!couchLobby) return true;
            }
            break;
        }
    }
    couch_draw_firefight_lobby(device,menuSeat);
    return true;
}

static void ff_draw_hud(int i,int w,int h) {
    if(enemyLab) {enemy_lab_hud(w,h);return;}
    if(fpSaveEnabled && fpSaveError)DrawText("Firefight save failed - check save-folder access/free space",12,h-42,14,ORANGE);
    if(gameMode!=GAME_MODE_FIREFIGHT || i>=firefightHumans) return;
    if(firefightWaveState==FIREFIGHT_STATE_LOOT && combatantLife[i]==LIFE_ALIVE){
        int ready=0,total=0,fs=w<700?12:16;
        for(int n=0;n<firefightHumans;n++)if(combatantLife[n]!=LIFE_UNUSED){total++;ready+=prepReady[n];}
        int seat=netTransport.role==NET_ROLE_CLIENT?net_local_index_for_slot(i):i;
        if(seat<0)seat=i;
        const char *key=ct_hint(i,CT_READY);
        const char *line=TextFormat("%s: %s | Skip loot (%d/%d ready)",key,prepReady[i]?"Cancel":"Ready",ready,total);
        int width=MeasureText(line,fs),x=(w-width)/2;
        DrawRectangle(x-5,62,width+10,fs+4,Fade(BLACK,.65f));DrawText(line,x,64,fs,prepReady[i]?GOLD:RAYWHITE);
    }
    if(firefightWaveState==FIREFIGHT_STATE_INTERMISSION && !firefightPractice && combatantLife[i]==LIFE_ALIVE){
        int fs=w<700?12:16,step=fs+4,y=64;
        bool pad=playerInput[i]==INPUT_TYPE_GAMEPAD;
        const WaveDefinition *next=&ff_waves[firefightWave%FF_WAVE_COUNT];int total=0;
        for(int t=0;t<FF_TYPE_COUNT;t++)total+=ff_count(firefightWave+1,fp_team_size(),t);
        const char *lines[4];
        lines[0]=TextFormat("%s %s",ff_upgrade_label(i,prepChoices[i]),prepReady[i]?"[READY]":"");
        lines[1]=TextFormat("Harvest %u/8    Matter %u/8    Speed %u/8",personalRanks[i][0],personalRanks[i][1],personalRanks[i][2]);
        lines[2]=TextFormat("Next: %s (%d enemies)",next->name,total);
        lines[3]=prepMenuOpen[i]?TextFormat("%s / %s choose | %s ready | %s build",ct_hint(i,CT_PREP_LEFT),ct_hint(i,CT_PREP_RIGHT),ct_hint(i,CT_READY),ct_hint(i,CT_PREP_MENU)):TextFormat("%s: upgrades / ready to skip",ct_hint(i,CT_PREP_MENU));
        int rows=prepMenuOpen[i]?4:1;
        for(int n=0;n<rows;n++){const char *line=rows==1?lines[3]:lines[n];int width=MeasureText(line,fs),x=(w-width)/2;
            DrawRectangle(x-5,y+n*step-2,width+10,step,Fade(BLACK,.65f));DrawText(line,x,y+n*step,fs,n==0?GOLD:RAYWHITE);}
        return;
    }
    int font=w<700?16:20;
    for(int boss=MAX_PLAYERS;boss<activePlayers;boss++)if(players[boss].respawn_timer<=0 && players[boss].enemyType==ENEMY_TYPE_FOUNDRY) {
        EnemySpecialState *s=&enemySpecial[boss];int lost=0;for(int bit=0;bit<4;bit++)lost+=(s->lostMask>>bit)&1;
        int barWidth=w<700?230:340,x=(w-barWidth)/2,y=70;
        DrawRectangle(x-6,y-5,barWidth+12,44,Fade(BLACK,.85f));
        DrawText(enemy_core_open(boss)?TextFormat("CORE EXPOSED %.0f / %.0f",s->coreHealth,s->coreMax):TextFormat("FOUNDRY: Break 2 supports (%d/2)",lost<2?lost:2),x,y,w<700?12:16,enemy_core_open(boss)?GOLD:ORANGE);
        if(s->blockedCue>0)DrawText("CORE PROTECTED - SHOOT ORANGE SUPPORTS",x,y+38,w<700?10:14,ORANGE);
        if(s->coreCue>0)DrawText("SUPPORTS BROKEN - ATTACK THE GOLD CORE",x,y+38,w<700?10:14,GOLD);
        DrawRectangle(x,y+24,barWidth,7,DARKGRAY);
        DrawRectangle(x,y+24,(int)(barWidth*clampf(s->coreHealth/fmaxf(1,s->coreMax),0,1)),7,GOLD);break;
    }
    const char *text=NULL;
    if(combatantLife[i]==LIFE_DOWNED) text=TextFormat("DOWNED | Awaiting revive %.1f / 3s",reviveProgress[i]);
    else if(combatantLife[i]==LIFE_SPECTATING) text="Spectating until wave clear";
    else if(combatantLife[i]==LIFE_WAITING) text=TextFormat("Respawn in %.0fs",players[i].respawn_timer);
    else if(firefightPractice) {
        const char *steps[]={"Melee a block to harvest Matter", "Shoot the enemy until its shield breaks", "Finish the exposed enemy with melee", "Expose the next enemy; throw debris to finish", "Training complete!"};
        text=steps[practiceStep<5?practiceStep:4];
    } else {
        for(int j=0;j<firefightHumans;j++) if(combatantLife[j]==LIFE_DOWNED) {
            text=TextFormat("P%d: %s to revive",j+1,ct_hint(i,CT_REVIVE)); break;
        }
        if(!text && players[i].matter<1) text="No Matter: melee blocks to harvest";
        if(!text) {
            Vector3 dir; float angle;
            if(find_aim_assist_target(i,&dir,&angle) && angle<12) {
                for(int j=MAX_PLAYERS;j<MAX_COMBATANTS;j++) if(players[j].respawn_timer<=0 && players[j].isExposed) {
                    Vector3 delta=v_norm(v_sub(combatant_target_position(j),players[i].pos));
                    if(v_dot(delta,player_forward(&players[i]))>.97f) {
                        text=playerInput[i]==INPUT_TYPE_GAMEPAD?"EXPOSED: melee (A/bottom face) or throw (LT)":i==0?"EXPOSED: melee Z or throw R":"EXPOSED: melee M or throw P"; break;
                    }
                }
            }
        }
        if(!text && firefightEnemiesSpawned<firefightWaveEnemiesTotal) text=TextFormat("Incoming: %s entrance",ffEntrance?"EAST":"WEST");
    }
    if(text) {
        /* Keep the hint between the radar and ability icons, above the grenade row. */
        int panelX=HUD_PADDING_X+2*hud_radar_radius(h)+16;
        int panelW=w-18-2*((w<700?40:56)+12)-8-panelX-6;
        if(panelW<1)return;
        int fs=font;
        while(fs>12 && MeasureText(text,fs)>panelW) fs--;
        char lines[4][128]={{0}};int count=0,width=0;
        const char *next=text;
        while(*next && count<4){
            int length=0,space=0;
            while(next[length] && length<(int)sizeof(lines[0])-1){
                lines[count][length]=next[length];lines[count][length+1]=0;
                if(MeasureText(lines[count],fs)>panelW && length>0)break;
                if(next[length]==' ')space=length;
                length++;
            }
            if(next[length] && space>0)length=space;
            lines[count][length]=0;
            int lineWidth=MeasureText(lines[count],fs);if(lineWidth>width)width=lineWidth;
            next+=length;while(*next==' ')next++;
            count++;
        }
        int y=h-155;
        DrawRectangle(panelX-6,y-4,width+12,count*(fs+2)+6,Fade(BLACK,.8f));
        for(int n=0;n<count;n++)DrawText(lines[n],panelX,y+n*(fs+2),fs,GOLD);
    }
    /* Equipped gun costs are shown beside the two-slot equipment HUD. */
}

static bool couch_frame(void) {
    if(ctMenuOpen&&netTransport.role==NET_ROLE_OFFLINE)return ct_menu_frame();
    if(netTransport.role!=NET_ROLE_OFFLINE){
        if(gameMode!=GAME_MODE_FIREFIGHT||gameState!=GAME_STATE_GAMEOVER)return false;
        BeginDrawing();combat_ui_results();DrawText(netTransport.role==NET_ROLE_HOST?"Enter / A: new run   Esc / B: leave":"Waiting for host   Esc / B: leave",48,GetScreenHeight()-45,22,GOLD);EndDrawing();
        if(couch_back()){net_transport_shutdown(&netTransport);netRequestedRole=NET_ROLE_OFFLINE;netLobbyStarted=false;gameState=GAME_STATE_MENU;couchLobby=false;}
        else if(netTransport.role==NET_ROLE_HOST&&couch_confirm()){ResetGame();gameState=GAME_STATE_PLAYING;fp_network_reset();}
        return true;
    }
    bool confirm=couch_confirm(), back=couch_back(), pausePressed=IsKeyPressed(KEY_PAUSE);
    couchNavDelay-=GetFrameTime();
    if(couchAdvanced) {
        if(back) couchAdvanced=false;
        return false;
    }
    if(gameState==GAME_STATE_PLAYING) {
        for(int i=0;i<multiplayerActivePlayers;i++) if(multiplayerPlayerInput[i]==INPUT_TYPE_GAMEPAD &&
            (!IsGamepadAvailable(seat_device(i))||couch_button(i,GAMEPAD_BUTTON_MIDDLE_RIGHT))) {
            gameState=GAME_STATE_PAUSED; couchSelection=0; break;
        }
        return false;
    }
    if(gameState!=GAME_STATE_MENU && gameState!=GAME_STATE_PAUSED && gameState!=GAME_STATE_GAMEOVER) return false;
    if(couchSettings) {ct_open();return ct_menu_frame();}
    if(gameState==GAME_STATE_PAUSED) {
        bool justPaused=ctPauseOpened;ctPauseOpened=false;
        int missing=-1;
        for(int i=0;i<multiplayerActivePlayers;i++) if(multiplayerPlayerInput[i]==INPUT_TYPE_GAMEPAD&&!IsGamepadAvailable(seat_device(i))) {missing=i;break;}
        if(missing>=0) for(int d=0;d<4;d++) if(IsGamepadAvailable(d)&&IsGamepadButtonPressed(d,GAMEPAD_BUTTON_MIDDLE_RIGHT)) {
            bool used=false;for(int j=0;j<multiplayerActivePlayers;j++) if(j!=missing&&multiplayerPlayerInput[j]==INPUT_TYPE_GAMEPAD&&seat_device(j)==d) used=true;
            if(!used) localSeats[missing].device=d;
        }
        couchSelection=(couchSelection+couch_axis(false)+3)%3;
        BeginDrawing();couch_title("PAUSED");
        couch_row(0,"Resume",couchSelection==0);couch_row(1,"Controls & Settings",couchSelection==1);couch_row(2,"Return to lobby",couchSelection==2);
        if(missing>=0) DrawText(TextFormat("P%d disconnected. Reconnect, or press Start on a free controller to reassign.",missing+1),48,310,20,GOLD);
        EndDrawing();
        if(!justPaused && missing<0 && (back||couch_menu_button(GAMEPAD_BUTTON_MIDDLE_RIGHT)))gameState=GAME_STATE_PLAYING;
        if(!justPaused && (confirm || pausePressed)) {
            if(couchSelection==0&&missing<0) gameState=GAME_STATE_PLAYING;
            if(couchSelection==1) couchSettings=true;
            if(couchSelection==2) {if(enemyLab) enemy_lab_exit();else couch_return_to_lobby();}
        }
        return true;
    }
    if(gameState==GAME_STATE_GAMEOVER) {
        couchSelection=(couchSelection+couch_axis(false)+2)%2;
        if(gameMode==GAME_MODE_FIREFIGHT){
            BeginDrawing();combat_ui_results();
            int y=GetScreenHeight()-65;
            DrawText(couchSelection==0?"> Retry":"  Retry",56,y,26,couchSelection==0?GOLD:LIGHTGRAY);
            DrawText(couchSelection==1?"> Lobby":"  Lobby",240,y,26,couchSelection==1?GOLD:LIGHTGRAY);
            DrawText(couch_menu_device()<0?"Arrows: select   Enter: confirm":"D-pad: select   A: confirm",56,y+34,16,LIGHTGRAY);
            EndDrawing();
            if(confirm){if(couchSelection==0)couch_launch();else couch_return_to_lobby();}
            return true;
        }
        BeginDrawing();couch_title(gameMode==GAME_MODE_FIREFIGHT?(firefightWaveState==FIREFIGHT_STATE_VICTORY?"VICTORY":"FIREFIGHT DEFEAT"):TextFormat("PLAYER %d WINS",winnerId));
        couch_row(0,"Rematch",couchSelection==0);couch_row(1,"Lobby",couchSelection==1);
        DrawText(gameMode==GAME_MODE_FIREFIGHT?TextFormat("Wave %d | Team score %d",firefightWave,firefightScore):TextFormat("First to %d points",winningScore),56,230,24,GOLD);
        for(int i=0;i<multiplayerActivePlayers;i++) {
            const char *stats=gameMode==GAME_MODE_FIREFIGHT?
                TextFormat("P%d: %d kills | %d physics kills | %d revives",i+1,players[i].kills,players[i].debrisKills,reviveCount[i]):
                TextFormat("P%d: %d points | %d kills | %d deaths",i+1,player_points(&players[i]),players[i].kills,players[i].deaths);
            DrawText(stats,56,278+36*i,22,RAYWHITE);
        }
        EndDrawing();
        if(confirm) {
            if(couchSelection==0) couch_launch();
            else {gameState=GAME_STATE_MENU;couchLobby=true;memset(couchReady,0,sizeof(couchReady));}
        }
        return true;
    }
    if(couchFirefightMenu) {
        bool available=fp_save_available();
        couchSelection=(couchSelection+couch_axis(false)+3)%3;
        BeginDrawing();couch_draw_firefight_options(available);
        EndDrawing();
        if(back || (confirm && couchSelection==2)){couchFirefightMenu=false;couchSelection=0;}
        else if(confirm && couchSelection==0 && available) {
            if(fp_save_continue()){couchFirefightMenu=false;couchSelection=0;}
        } else if(confirm && couchSelection==1)couch_begin_lobby(false);
        return true;
    }
    if(couchLobby) {
        if(gameMode==GAME_MODE_FIREFIGHT && !firefightPractice)return couch_firefight_lobby_frame(confirm,back);
        couch_join_lobby_seats();
        int count=firefightPractice?1:multiplayerActivePlayers;
        bool all=true;
        for(int i=0;i<count;i++) {
            if(couch_button(i,GAMEPAD_BUTTON_RIGHT_FACE_DOWN)||(multiplayerPlayerInput[i]==INPUT_TYPE_KEYBOARD&&IsKeyPressed(i==0?KEY_ENTER:KEY_RIGHT_SHIFT))) couchReady[i]=!couchReady[i];
            if(i>0&&(couch_button(i,GAMEPAD_BUTTON_RIGHT_FACE_RIGHT)||(multiplayerPlayerInput[i]==INPUT_TYPE_KEYBOARD&&IsKeyPressed(KEY_BACKSPACE)))) {
                couch_remove_lobby_seat(i);all=false;break;
            }
            all &= couchReady[i];
        }
        int change=couch_axis(true);
        if(change && gameMode==GAME_MODE_DEATHMATCH) {
            currentWorldType=(WorldType)((currentWorldType+change+WORLD_TYPE_COUNT)%WORLD_TYPE_COUNT);
            useCustomMap=false;memset(couchReady,0,sizeof(couchReady));all=false;
        }
        if(gameMode==GAME_MODE_DEATHMATCH && (IsKeyPressed(KEY_TAB)||couch_menu_button(GAMEPAD_BUTTON_RIGHT_FACE_UP))) {
            ce_library(true);memset(couchReady,0,sizeof(couchReady));all=false;
        }
        BeginDrawing();couch_title(firefightPractice?"LEARN COMBAT":gameMode==GAME_MODE_FIREFIGHT?"FIREFIGHT LOBBY":"LOCAL VERSUS LOBBY");
        couch_row(0,firefightPractice?"Harvest > expose > melee > throw":"Classic deathmatch",false);
        if(gameMode==GAME_MODE_FIREFIGHT)couch_row(1,useCustomMap&&cmRuntime?TextFormat("Arena: %s",cmRuntime->name):"Arena: Foundry Holdout",false);
        else {
            const char *names[]={"Greek Temple","Megalith","Sun-Henge","Forerunner","Citadel","Test Arena","Blood Arena","Procedural","Crosscut"};
            couch_row(1,useCustomMap?TextFormat("Map: %s",cmRuntime?cmRuntime->name:"Choose map"):TextFormat("Arena: %s | Left/right: change",names[currentWorldType]),false);
        }
        for(int i=0;i<count;i++) couch_row(i+2,TextFormat("P%d: %s %d | %s",i+1,multiplayerPlayerInput[i]==INPUT_TYPE_GAMEPAD?"Controller":"Keyboard",multiplayerPlayerInput[i]==INPUT_TYPE_GAMEPAD?seat_device(i)+1:i+1,couchReady[i]?"READY":"Not ready"),couchReady[i]);
        DrawText("Start: join | Bottom face / Enter / RShift: ready | K: add keyboard P2",48,465,18,LIGHTGRAY);
        if(useCustomMap&&cmError[0])DrawText(cmError,48,525,16,ORANGE);
        DrawText(gameMode==GAME_MODE_DEATHMATCH?"Back: leave | Top face / Tab: use custom map":"Back: leave | Y / Tab: map library | H: host LAN",48,492,18,LIGHTGRAY);EndDrawing();
        if(back) {couchLobby=false;memset(couchReady,0,sizeof(couchReady));}
        else if(all) couch_launch();
        return true;
    }
    couchSelection=(couchSelection+couch_axis(false)+7)%7;
    BeginDrawing();couch_title("CONSTRUCTOR BRAWLER");clarity_menu();
    const char *items[]={"Firefight","Local versus","Learn combat","Controls & Settings","LAN / advanced","Enemy Lab","Creative editor"};
    for(int i=0;i<7;i++) couch_row(i,items[i],couchSelection==i);
    DrawText(couch_menu_device()>=0?"D-pad / stick: navigate":"Arrow keys: navigate",48,455,18,LIGHTGRAY);DrawText(couch_menu_device()>=0?"Bottom face: confirm":"Enter: confirm",48,480,18,LIGHTGRAY);EndDrawing();
    if(confirm) {
        if(couchSelection==0){gameMode=GAME_MODE_FIREFIGHT;firefightPractice=false;couch_firefight_options();}
        else if(couchSelection==1||couchSelection==2) {gameMode=couchSelection==1?GAME_MODE_DEATHMATCH:GAME_MODE_FIREFIGHT;couch_begin_lobby(couchSelection==2);}
        else if(couchSelection==3)couchSettings=true;
        else if(couchSelection==5)enemy_lab_start(ENEMY_TYPE_SCRAPPER);
        else if(couchSelection==6){ResetCreative();gameState=GAME_STATE_CREATIVE;}
        else {couchAdvanced=true;firefightPractice=false;gameMode=GAME_MODE_DEATHMATCH;activePlayers=clamp_active_players(multiplayerActivePlayers);}
    }
    return true;
}
