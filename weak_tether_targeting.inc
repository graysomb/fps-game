/* Read-only acquisition: searching must never wake or activate candidates. */
static bool weak_tether_target_valid(int owner,int id){
    if(id<0 || id>=voxel_count || go_shielded(id))return false;
    Voxel *v=&voxels[id];
    if(v->isBullet || v->type!=0 || voxel_is_fluid(v) || (v->simulate && !v->vgs_active))return false;
    return tetherTag[id]<=0 || tetherTag[id]==owner+1;
}
static RayCollision weak_tether_surface(int id,Ray ray,float reach){
    Voxel *v=&voxels[id];Vector3 shift=v_sub(world_image(v->pos,ray.position),v->pos);
    VoxelWorldBounds b;if(v->simulate)voxel_particle_world_bounds(v,&b);else voxel_world_bounds(v,&b);
    RayCollision hit=GetRayCollisionBox(ray,(BoundingBox){v_add((Vector3){b.minx,b.miny,b.minz},shift),v_add((Vector3){b.maxx,b.maxy,b.maxz},shift)});
    if(!hit.hit || hit.distance>reach || !v->simulate)return hit;
    hit=(RayCollision){.distance=FLT_MAX};
    for(int face=0;face<6;face++){
        Vector3 q[4];for(int k=0;k<4;k++)q[k]=v_add(v->particles[face_corner_indices[face][k]]->pos,shift);
        RayCollision triangles[]={GetRayCollisionTriangle(ray,q[0],q[1],q[2]),GetRayCollisionTriangle(ray,q[1],q[3],q[2])};
        for(int k=0;k<2;k++)if(triangles[k].hit && triangles[k].distance<hit.distance)hit=triangles[k];
    }
    if(hit.hit && v_dot(hit.normal,ray.direction)>0)hit.normal=v_mul(hit.normal,-1);
    return hit;
}
static bool weak_tether_visible(int id,Ray ray,float distance){
    VoxelHit block;
    if(first_voxel_hit_detailed(ray,fmaxf(0,distance-.002f),id,false,&block))return false;
    /* Dynamic cells can extend outside their hashed center cell. */
    ensure_dynamic_voxels();
    for(int n=0;n<dynamic_voxel_count;n++){
        int other=dynamic_voxels[n];Voxel *v=&voxels[other];
        if(other==id || !v->vgs_active || v->isBullet || v->type!=0 || voxel_is_fluid(v))continue;
        RayCollision h=weak_tether_surface(other,ray,distance);
        if(h.hit && h.distance<distance-.002f)return false;
    }
    return true;
}
static bool weak_tether_assist(int owner,Ray aim,VoxelHit *out){
    aim.direction=v_norm(aim.direction);
    float best=FLT_MAX,bestOffset=FLT_MAX;uint64_t bestIdentity=UINT64_MAX;bool found=false;
    float slope=tanf(WEAK_TETHER_ASSIST_DEGREES*DEG2RAD);
    for(int id=0;id<voxel_count;id++){
        Voxel *v=&voxels[id];if(!weak_tether_target_valid(owner,id))continue;
        VoxelWorldBounds bounds;if(v->simulate)voxel_particle_world_bounds(v,&bounds);else voxel_world_bounds(v,&bounds);
        Vector3 shift=v_sub(world_image(v->pos,aim.position),v->pos);
        BoundingBox box={v_add((Vector3){bounds.minx,bounds.miny,bounds.minz},shift),v_add((Vector3){bounds.maxx,bounds.maxy,bounds.maxz},shift)};
        Vector3 center=v_mul(v_add(box.min,box.max),.5f);
        float depth=v_dot(v_sub(center,aim.position),aim.direction);
        Vector3 axis=v_add(aim.position,v_mul(aim.direction,clampf(depth,0,TETHER_RANGE)));
        Vector3 point={clampf(axis.x,box.min.x,box.max.x),clampf(axis.y,box.min.y,box.max.y),clampf(axis.z,box.min.z,box.max.z)};
        Vector3 offset=v_sub(point,aim.position);float distance=v_length(offset);
        if(distance<.001f || distance>TETHER_RANGE+.001f)continue;
        float forward=v_dot(offset,aim.direction),lateral=v_length(v_sub(offset,v_mul(aim.direction,forward)));
        if(forward<=0 || lateral>fminf(WEAK_TETHER_ASSIST_RADIUS,forward*slope))continue;
        Ray ray={aim.position,v_mul(offset,1/distance)};
        /* The candidate ray uses the game's occlusion and physical armor rules.
         * Aim slightly inside the surface to avoid grazing-edge precision misses. */
        Vector3 inward=v_add(point,v_mul(v_sub(center,point),.01f));
        ray.direction=v_norm(v_sub(inward,aim.position));
        RayCollision surface=weak_tether_surface(id,ray,TETHER_RANGE);
        if(!surface.hit || surface.distance<0 || surface.distance>TETHER_RANGE)continue;
        VoxelHit hit={id,v->gx,v->gy,v->gz,surface.distance,surface.normal};
        Vector3 contact=v_mul(ray.direction,hit.t);
        forward=v_dot(contact,aim.direction);lateral=v_length(v_sub(contact,v_mul(aim.direction,forward)));
        if(forward<=0 || lateral>fminf(WEAK_TETHER_ASSIST_RADIUS,forward*slope) || hit.t>TETHER_RANGE)continue;
        if(hit.t>best+.0001f || (fabsf(hit.t-best)<=.0001f && (lateral>bestOffset+.0001f ||
           (fabsf(lateral-bestOffset)<=.0001f && v->identity>=bestIdentity))))continue;
        if(!weak_tether_visible(id,ray,hit.t))continue;
        best=hit.t;bestOffset=lateral;bestIdentity=v->identity;*out=hit;found=true;
    }
    return found;
}
