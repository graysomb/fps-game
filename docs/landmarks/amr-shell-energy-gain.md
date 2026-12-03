# Energy growth in thin AMR shells

A December 2026 Metal diagnostic reproduced kinetic energy growth in a free-floating shell after a single velocity perturbation. Holding the mesh fixed and disabling only the shape corrections for extrapolating partial cells made the perturbation decay. This distinguishes a source of amplification from the initial ground overlap that disturbed the tower in the gameplay demo.

## Controlled comparison

The shell measured 8 × 8 × 16 m externally, with a 7 m square cavity and 0.5 m walls, base, and roof. All occupied voxels used full-mass Structural material. The harness capped the AMR cell size at 2 m and froze the resulting topology, with 1,160 active particles. It disabled gravity, collision response, and fracture. Damping stayed at the engine setting.

The initial horizontal velocity varied linearly with height. The harness subtracted the mass-weighted mean velocity and scaled the field to 0.1 m/s mass-weighted RMS. Particle positions started at rest geometry. At each tick it summed ½ m |v|² over active particles and divided by the initial kinetic energy. The plot compares runs with the same geometry, initial mesh, masses, and disturbance.

![Kinetic energy relative to its initial value over two seconds](amr-shell-energy-gain.png)

At one second, the baseline reached **552 times its initial kinetic energy**. Skipping shape projection for partial cells where any virtual corner's absolute reconstruction weights summed to more than 1.001 reduced energy to **0.09 times its initial value**. The diagnostic kept those cells and their particles in the simulation. Disabling hierarchy welds alone also allowed growth.

## Interpretation and limits

A partial cell reconstructs a virtual cube from occupied anchor particles. Signed reconstruction weights can magnify differential anchor motion at a virtual corner. The shape solver projects that cube toward its rest shape and maps its correction back to the anchors. Corrected displacement contributes to velocity. One hypothesis is that this round trip does positive work on particular bending or shear patterns. The comparison isolates the extrapolating partial-cell shape constraints as a group. It does not isolate the responsible matrix operation. See the [embedding builder](../../fps_ray.c) and the Metal functions [amrLoadCorners, solveVgs, and finalizeParticle](../../shaders/pbd/pbd_pipeline.metal).

In a separate four-second sweep at 16 m height with the same 2 m cell cap and adaptive refinement enabled, one- and two-voxel walls amplified the perturbation. Four-voxel walls and the solid pillar dissipated it. Changing tower height alone gave no monotonic trend. With the default coarse starting mesh, the small disturbance decayed at each height tested (8, 16, and 24 m). Thickness relative to the active cell size is a better lead than overall tower slenderness alone.

The free-flight test establishes that floor contact and changes of refinement level are unnecessary for this instability. It does not establish how much of the filmed tower collapse this mechanism caused. A discriminating follow-up is to measure work per constraint in the filmed configuration and locate the first partial cells adding energy before buckling.
