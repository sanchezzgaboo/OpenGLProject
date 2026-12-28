#ifndef GAS_KERNEL_H
#define GAS_KERNEL_H

#include <stddef.h>

// The loops of gas.cpp. All of them work on a row of bricks along x, with several at a time. The units are the ones of the solver: the side
// of a brick, the speed of sound and the density of the air that is still. The pressure is the difference with the one of that air, 1/gamma
enum { GAS_VALUES = 8 };                         // density, the three parts of the velocity (or of the momentum), pressure (or energy), and three colors of smoke
struct GasRow {
    const float* w[GAS_VALUES];                  // of the brick before the first face
    ptrdiff_t along, side, other;                // steps to the next brick across the face, and in the other two directions
    int normal;                                  // direction of the face: 0, 1 or 2
    bool flat;                                   // one brick along z
    int count;                                   // faces. The ones until the next multiple of 8 are also written
    float viscosity;                             // of the air that is still
    // The sound is slower than the real one. Then the pressure of the wind would heat and cool the air many times more than it really does, and the centers
    // of the whirls would freeze. So the temperature only goes with the air, or through it: what is conserved is density by temperature, the pressure
    bool slow;
    float* f[GAS_VALUES];                        // what goes through each face
};
struct GasLimits { float speed, mach, thin, weak; int bad; };     // largest sum of the speeds in each direction, largest Mach number, least density and pressure, and bricks that were repaired

struct GasKernels {
    void (*fluxes)(const GasRow&);
    // From density, momentum and energy to density, velocity and pressure. It repairs what is not possible. air: 1, or 0 in the solids
    void (*values)(float* const u[GAS_VALUES], float* const w[GAS_VALUES], const float* air, int count, bool flat, bool slow, GasLimits&);
    // u = keep * before + (1 - keep) * (u + step * change)
    void (*advance)(float* u, const float* before, const float* change, const float* air, float keep, float step, int count);
};
const GasKernels& gasKernels();                  // the fastest ones of this processor

#endif // GAS_KERNEL_H
