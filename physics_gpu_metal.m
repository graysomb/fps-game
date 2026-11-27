#if defined(__APPLE__) && defined(FPS_GPU_METAL)

#import <Foundation/Foundation.h>
#import <Metal/Metal.h>
#include "physics_gpu_metal.h"
#include <stdio.h>
#include <string.h>

enum {
    METAL_REGULAR, METAL_HIERARCHY, METAL_SPHERE_TREE, METAL_SPHERE_STATIC, METAL_PIPELINES
};

typedef struct FpsMetalState {
    id<MTLDevice> device;
    id<MTLCommandQueue> queue;
    id<MTLLibrary> library;
    id<MTLComputePipelineState> pipeline[METAL_PIPELINES];
    id<MTLComputePipelineState> fine_pipeline;
    id<MTLBuffer> fine_buffer;
    bool has_hierarchy;
    int active_pipeline;
    id<MTLCommandBuffer> command_buffer;
    id<MTLComputeCommandEncoder> encoder;
    id<MTLBuffer> bound[FPS_GPU_BUFFER_COUNT];
    FpsGpuUniforms uniforms;
    MTLResourceOptions resource_options;
    double wait_start;
    bool managed;
    bool hierarchy_supported;
    bool resident_amr_supported;
} FpsMetalState;

static FpsMetalState metal_state;

static void fps_metal_error(char *out, size_t capacity, NSString *message) {
    if (!out || capacity == 0) return;
    const char *text = message ? [message UTF8String] : "unknown Metal error";
    snprintf(out, capacity, "%s", text ? text : "unknown Metal error");
}

bool fps_metal_initialize(const char *library_path, long long *max_buffer_size,
                          char *error, size_t error_capacity) {
    @autoreleasepool {
        memset(&metal_state, 0, sizeof(metal_state));
        metal_state.device = MTLCreateSystemDefaultDevice();
        if (!metal_state.device) {
            fps_metal_error(error, error_capacity, @"no Metal device is available");
            return false;
        }
        metal_state.queue = [metal_state.device newCommandQueue];
        if (!metal_state.queue) {
            fps_metal_error(error, error_capacity, @"unable to create the Metal command queue");
            fps_metal_shutdown();
            return false;
        }

#if defined(__arm64__)
        metal_state.managed = false;
        metal_state.resource_options = MTLResourceStorageModeShared;
#else
        metal_state.managed = true;
        metal_state.resource_options = MTLResourceStorageModeManaged;
#endif

        NSString *path = [NSString stringWithUTF8String:library_path ? library_path : ""];
        NSError *library_error = nil;
        NSString *source_path = [path stringByReplacingOccurrencesOfString:@".metallib" withString:@".metal"];
        if (![[NSFileManager defaultManager] fileExistsAtPath:source_path]) {
            source_path = @"shaders/pbd/pbd_pipeline.metal";
        }
        if ([[NSFileManager defaultManager] fileExistsAtPath:source_path]) {
            NSString *source = [NSString stringWithContentsOfFile:source_path encoding:NSUTF8StringEncoding error:nil];
            if (source) {
                NSString *header_path = [[source_path stringByDeletingLastPathComponent]
                                         stringByAppendingPathComponent:@"amr_subcell_kernel.h"];
                NSString *header = [NSString stringWithContentsOfFile:header_path encoding:NSUTF8StringEncoding error:nil];
                if (header) source = [source stringByReplacingOccurrencesOfString:@"#include \"amr_subcell_kernel.h\"" withString:header];
                MTLCompileOptions *opts = [[MTLCompileOptions alloc] init];
                metal_state.library = [metal_state.device newLibraryWithSource:source options:opts error:&library_error];
                [opts release];
            }
        }
        if (!metal_state.library) {
            metal_state.library = [metal_state.device newLibraryWithFile:path error:&library_error];
        }
        if (!metal_state.library) {
            fps_metal_error(error, error_capacity, [library_error localizedDescription]);
            fps_metal_shutdown();
            return false;
        }
        id<MTLFunction> hierarchy_marker = [metal_state.library newFunctionWithName:@"pbd_hierarchy_marker"];
        metal_state.hierarchy_supported = hierarchy_marker != nil;
        [hierarchy_marker release];
        id<MTLFunction> amr_marker = [metal_state.library newFunctionWithName:@"pbd_resident_amr_marker"];
        metal_state.resident_amr_supported = amr_marker != nil;
        [amr_marker release];
        bool separate_spheres = [metal_state.library.functionNames containsObject:@"pbd_sphere_pipelines_marker"];
        int pipeline_count = separate_spheres ? METAL_PIPELINES : METAL_SPHERE_TREE;
        for (int i = 0; i < pipeline_count; ++i) {
            bool has_hierarchy = i != METAL_REGULAR;
            MTLFunctionConstantValues *constants = [[MTLFunctionConstantValues alloc] init];
            [constants setConstantValue:&has_hierarchy type:MTLDataTypeBool atIndex:0];
            int sphere_mode = 0;
            if (i == METAL_SPHERE_TREE) sphere_mode = GPU_MODE_AMR_SPHERE_TREE_COLLISIONS;
            if (i == METAL_SPHERE_STATIC) sphere_mode = GPU_MODE_AMR_SPHERE_STATIC_COLLISIONS;
            if (separate_spheres) [constants setConstantValue:&sphere_mode type:MTLDataTypeInt atIndex:1];
            NSError *error_detail = nil;
            id<MTLFunction> function = [metal_state.library
                newFunctionWithName:@"pbd_pipeline_amr_coupled_tether"
                constantValues:constants error:&error_detail];
            [constants release];
            if (function) {
                metal_state.pipeline[i] = [metal_state.device newComputePipelineStateWithFunction:function
                                                                                           error:&error_detail];
                [function release];
            }
            if (!metal_state.pipeline[i]) {
                fps_metal_error(error, error_capacity, [error_detail localizedDescription]);
                fps_metal_shutdown();
                return false;
            }
            if (metal_state.pipeline[i].maxTotalThreadsPerThreadgroup < 128) {
                fps_metal_error(error, error_capacity,
                                @"Metal device does not support the solver's 128-thread workgroup");
                fps_metal_shutdown();
                return false;
            }
        }
        id<MTLFunction> fine = [metal_state.library newFunctionWithName:@"amr_fine_material"];
        if (fine) {
            metal_state.fine_pipeline = [metal_state.device newComputePipelineStateWithFunction:fine error:&library_error];
            [fine release];
        }
        if (!metal_state.fine_pipeline || metal_state.fine_pipeline.maxTotalThreadsPerThreadgroup < 128) {
            fps_metal_error(error, error_capacity, [library_error localizedDescription] ?: @"missing AMR subcell Metal kernel");
            fps_metal_shutdown();
            return false;
        }
        if (max_buffer_size) {
            if ([metal_state.device respondsToSelector:@selector(maxBufferLength)])
                *max_buffer_size = (long long)metal_state.device.maxBufferLength;
            else
                *max_buffer_size = 256ll * 1024ll * 1024ll;
        }
        return true;
    }
}

void fps_metal_shutdown(void) {
    @autoreleasepool {
        if (metal_state.encoder) {
            [metal_state.encoder endEncoding];
            [metal_state.encoder release];
            metal_state.encoder = nil;
        }
        if (metal_state.command_buffer) {
            [metal_state.command_buffer waitUntilCompleted];
            [metal_state.command_buffer release];
            metal_state.command_buffer = nil;
        }
        for (int i = 0; i < METAL_PIPELINES; ++i) [metal_state.pipeline[i] release];
        [metal_state.fine_buffer release];
        [metal_state.fine_pipeline release];
        [metal_state.library release];
        [metal_state.queue release];
        [metal_state.device release];
        memset(&metal_state, 0, sizeof(metal_state));
    }
}

bool fps_metal_solve_fine_cells(AmrFineSolve *patches, int count) {
    if (count == 0) return true;
    if (!patches || count < 0 || !metal_state.fine_pipeline) return false;
    @autoreleasepool {
        NSUInteger bytes = (NSUInteger)count * sizeof(*patches);
        if (bytes > metal_state.fine_buffer.length) {
            id<MTLBuffer> larger = [metal_state.device newBufferWithLength:bytes options:metal_state.resource_options];
            if (!larger) return false;
            [metal_state.fine_buffer release];
            metal_state.fine_buffer = larger;
        }
        id<MTLBuffer> buffer = metal_state.fine_buffer;
        memcpy(buffer.contents, patches, bytes);
        if (metal_state.managed) [buffer didModifyRange:NSMakeRange(0, bytes)];
        id<MTLCommandBuffer> command = [metal_state.queue commandBuffer];
        id<MTLComputeCommandEncoder> encoder = [command computeCommandEncoder];
        if (!encoder) return false;
        [encoder setComputePipelineState:metal_state.fine_pipeline];
        [encoder setBuffer:buffer offset:0 atIndex:0];
        [encoder dispatchThreadgroups:MTLSizeMake(count, 1, 1) threadsPerThreadgroup:MTLSizeMake(128, 1, 1)];
        [encoder endEncoding];
        if (metal_state.managed) {
            id<MTLBlitCommandEncoder> blit = [command blitCommandEncoder];
            if (!blit) return false;
            [blit synchronizeResource:buffer];
            [blit endEncoding];
        }
        [command commit];
        [command waitUntilCompleted];
        if (command.status != MTLCommandBufferStatusCompleted) return false;
        memcpy(patches, buffer.contents, bytes);
        return true;
    }
}

void *fps_metal_buffer_create(size_t size) {
    @autoreleasepool {
        if (!metal_state.device || size == 0) return NULL;
        id<MTLBuffer> buffer = [metal_state.device newBufferWithLength:size
                                                               options:metal_state.resource_options];
        return (void *)buffer;
    }
}

void fps_metal_buffer_destroy(void *handle) {
    @autoreleasepool {
        id<MTLBuffer> buffer = (id<MTLBuffer>)handle;
        if (!buffer) return;
        for (int i = 0; i < FPS_GPU_BUFFER_COUNT; ++i) {
            if (metal_state.bound[i] == buffer) metal_state.bound[i] = nil;
        }
        [buffer release];
    }
}

bool fps_metal_buffer_update(void *handle, const void *data, size_t size, size_t offset) {
    id<MTLBuffer> buffer = (id<MTLBuffer>)handle;
    if (!buffer || !data || offset > buffer.length || size > buffer.length - offset) return false;
    memcpy((uint8_t *)buffer.contents + offset, data, size);
    if (metal_state.managed) {
        [buffer didModifyRange:NSMakeRange(offset, size)];
    }
    return true;
}

bool fps_metal_buffer_read(void *handle, void *data, size_t size, size_t offset) {
    id<MTLBuffer> buffer = (id<MTLBuffer>)handle;
    if (!buffer || !data || offset > buffer.length || size > buffer.length - offset) return false;
    memcpy(data, (const uint8_t *)buffer.contents + offset, size);
    return true;
}

void fps_metal_bind_buffer(int slot, void *handle) {
    if (slot < 0 || slot >= FPS_GPU_BUFFER_COUNT) return;
    metal_state.bound[slot] = (id<MTLBuffer>)handle;
    if (metal_state.encoder && metal_state.bound[slot]) {
        [metal_state.encoder setBuffer:metal_state.bound[slot] offset:0 atIndex:(NSUInteger)slot];
    }
}

void fps_metal_set_uniforms(const FpsGpuUniforms *uniforms) {
    if (uniforms) metal_state.uniforms = *uniforms;
}

void fps_metal_set_vgs_color(int color) {
    metal_state.uniforms.vgs_color = color;
}

void fps_metal_set_vgs_layer(int begin, int count) {
    metal_state.uniforms.integer_padding[0] = begin;
    metal_state.uniforms.integer_padding[1] = count;
}

bool fps_metal_supports_vgs_hierarchy(void) {
    return metal_state.hierarchy_supported;
}

bool fps_metal_supports_resident_amr(void) {
    return metal_state.resident_amr_supported;
}

static FpsMetalProfileInfo metal_profile = { 0 };

static inline double metal_time_now_ms(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC_RAW, &ts);
    return (double)ts.tv_sec * 1000.0 + (double)ts.tv_nsec / 1000000.0;
}

void fps_metal_get_profile_info(FpsMetalProfileInfo *out) {
    if (out) *out = metal_profile;
}

bool fps_metal_begin_batch(bool has_hierarchy) {
    @autoreleasepool {
        if (!metal_state.queue || metal_state.command_buffer || metal_state.encoder) return false;
        metal_profile.last_encode_ms = 0.0;
        metal_profile.last_dispatch_count = 0;
        metal_state.command_buffer = [[metal_state.queue commandBuffer] retain];
        if (!metal_state.command_buffer) return false;
        metal_state.encoder = [[metal_state.command_buffer computeCommandEncoder] retain];
        if (!metal_state.encoder) {
            [metal_state.command_buffer release];
            metal_state.command_buffer = nil;
            return false;
        }
        metal_state.has_hierarchy = has_hierarchy;
        metal_state.active_pipeline = has_hierarchy;
        [metal_state.encoder setComputePipelineState:metal_state.pipeline[has_hierarchy]];
        for (int i = 0; i < FPS_GPU_BUFFER_COUNT; ++i) {
            if (!metal_state.bound[i]) {
                [metal_state.encoder endEncoding];
                [metal_state.encoder release];
                metal_state.encoder = nil;
                [metal_state.command_buffer release];
                metal_state.command_buffer = nil;
                return false;
            }
            [metal_state.encoder setBuffer:metal_state.bound[i] offset:0 atIndex:(NSUInteger)i];
        }
        return true;
    }
}

static bool fps_metal_encode(int mode, int count, id<MTLBuffer> indirect, size_t offset) {
    @autoreleasepool {
        if (!metal_state.command_buffer || !metal_state.encoder || count < 0) return false;
        double t0 = metal_time_now_ms();
        if (metal_profile.last_dispatch_count > 0) {
            [metal_state.encoder memoryBarrierWithScope:MTLBarrierScopeBuffers];
        }
        int pipeline = metal_state.has_hierarchy;
        if (metal_state.has_hierarchy && metal_state.pipeline[METAL_SPHERE_TREE]) {
            if (mode == GPU_MODE_AMR_SPHERE_TREE_COLLISIONS) pipeline = METAL_SPHERE_TREE;
            if (mode == GPU_MODE_AMR_SPHERE_STATIC_COLLISIONS) pipeline = METAL_SPHERE_STATIC;
        }
        if (pipeline != metal_state.active_pipeline) {
            [metal_state.encoder setComputePipelineState:metal_state.pipeline[pipeline]];
            metal_state.active_pipeline = pipeline;
        }
        metal_state.uniforms.mode = mode;
        [metal_state.encoder setBytes:&metal_state.uniforms length:sizeof(metal_state.uniforms) atIndex:FPS_GPU_BUFFER_COUNT];
        MTLSize threads = MTLSizeMake(128, 1, 1);
        if (indirect) {
            [metal_state.encoder dispatchThreadgroupsWithIndirectBuffer:indirect
                                                   indirectBufferOffset:offset
                                                  threadsPerThreadgroup:threads];
        } else if (count > 0) {
            MTLSize groups = MTLSizeMake(((NSUInteger)count + 127u) / 128u, 1, 1);
            [metal_state.encoder dispatchThreadgroups:groups threadsPerThreadgroup:threads];
        }
        metal_profile.last_encode_ms += (metal_time_now_ms() - t0);
        metal_profile.last_dispatch_count++;
        return true;
    }
}

bool fps_metal_dispatch(int mode, int count) {
    return count <= 0 || fps_metal_encode(mode, count, nil, 0);
}

bool fps_metal_dispatch_indirect(int mode, void *buffer, size_t offset) {
    return fps_metal_encode(mode, 1, (id<MTLBuffer>)buffer, offset);
}

bool fps_metal_commit_batch(bool wait) {
    @autoreleasepool {
        if (!metal_state.command_buffer) return false;
        if (metal_state.encoder) {
            [metal_state.encoder endEncoding];
            [metal_state.encoder release];
            metal_state.encoder = nil;
        }
        if (metal_state.managed) {
            static const int readback_slots[] = {
                FPS_GPU_BUFFER_PARTICLE, FPS_GPU_BUFFER_CELL, FPS_GPU_BUFFER_SIM_ID, FPS_GPU_BUFFER_VOXEL,
                FPS_GPU_BUFFER_CONTROL, FPS_GPU_BUFFER_CLONE_PARENT,
                FPS_GPU_BUFFER_AMR_STATE, FPS_GPU_BUFFER_AMR_CONTROL
            };
            id<MTLBlitCommandEncoder> blit = [metal_state.command_buffer blitCommandEncoder];
            if (!blit) {
                [metal_state.command_buffer release];
                metal_state.command_buffer = nil;
                return false;
            }
            for (size_t i = 0; i < sizeof(readback_slots)/sizeof(readback_slots[0]); ++i) {
                id<MTLBuffer> buffer = metal_state.bound[readback_slots[i]];
                if (buffer) [blit synchronizeResource:buffer];
            }
            [blit endEncoding];
        }
        metal_state.wait_start = metal_time_now_ms();
        [metal_state.command_buffer commit];
        if (wait) {
            return fps_metal_wait_batch();
        }
        return true;
    }
}

bool fps_metal_wait_batch(void) {
    @autoreleasepool {
        if (!metal_state.command_buffer) return true;
        [metal_state.command_buffer waitUntilCompleted];
        double t_wait_end = metal_time_now_ms();
        metal_profile.last_wait_ms = t_wait_end - metal_state.wait_start;
        CFTimeInterval gpu_start = metal_state.command_buffer.GPUStartTime;
        CFTimeInterval gpu_end = metal_state.command_buffer.GPUEndTime;
        metal_profile.last_gpu_exec_ms = (gpu_end > gpu_start) ? (gpu_end - gpu_start) * 1000.0 : 0.0;
        bool ok = metal_state.command_buffer.status == MTLCommandBufferStatusCompleted;
        [metal_state.command_buffer release];
        metal_state.command_buffer = nil;
        return ok;
    }
}

bool fps_metal_end_batch(void) {
    return fps_metal_commit_batch(true);
}

#else
typedef int fps_metal_translation_unit_is_empty;
#endif
