"""Measured exit profiles of the supersonic hydrogen combustor of Burrows &
Kurkov (1973), stage H6 of the hydrogen-first reacting flows.

At the exit of the combustor (x = 35.6 cm behind the lip) across the duct:
the total temperature, the Mach number and the mole fractions of H2 and
H2O. y (cm) is the height above the lower wall at the exit plane. The
numbers are those of the NASA NPARC Alliance Validation Archive
(Burrows-Kurkov supersonic combustor, study 2, file `exp.tar`:
bktemp.dat, bkmach.dat, bkh2.dat, bkh2o.dat; points repeated in the files
are listed once), digitised from Burrows & Kurkov, "Analytical and
experimental study of supersonic combustion of hydrogen in a vitiated
airstream", NASA TM X-2828 (1973). A work of the United States government.
"""

# (y cm, total temperature K)
TOTAL_TEMPERATURE = [
    (0.15190, 862.85), (0.45570, 996.53), (0.75949, 1312.5), (0.81646, 1494.8),
    (0.93671, 1519.1), (0.98734, 1677.1), (1.2405, 1938.4), (1.4494, 2491.3),
    (1.7278, 2819.4), (1.8797, 2983.5), (2.0380, 2825.5), (2.2025, 2637.2),
    (2.2342, 2594.6), (2.4937, 2497.4), (2.9937, 2424.5), (3.2532, 2388.0),
]

# (y cm, Mach number)
MACH = [
    (0.18384, 0.84000), (0.51347, 0.88174), (0.74168, 1.0487), (0.85578, 1.1009),
    (0.96989, 1.0800), (0.98891, 1.1374), (1.1537, 1.1374), (1.2488, 1.1635),
    (1.5341, 1.2730), (1.7623, 1.7217), (1.8193, 1.8052), (2.0475, 1.9565),
    (3.0491, 2.3948), (3.2710, 2.4104),
]

# (y cm, mole fraction of H2)
X_H2 = [
    (0.24684, 0.88715), (0.40506, 0.85938), (0.42405, 0.84549), (0.56962, 0.85243),
    (0.72785, 0.80035), (0.74684, 0.81944), (0.89873, 0.77604), (0.89873, 0.75521),
    (1.0570, 0.74306), (1.2278, 0.67361), (1.3987, 0.64410), (1.3987, 0.61806),
    (1.5633, 0.55903), (1.5633, 0.50694), (1.8861, 0.28472), (2.0506, 0.18403),
    (2.0506, 0.16319), (2.1835, 0.085069), (2.2785, 0.036458), (2.3291, 0.027778),
    (2.6835, 0.027778), (2.8354, 0.024306), (3.1392, 0.024306), (3.7468, 0.064236),
    (3.8101, 0.020833), (3.9177, 0.062500), (3.9873, 0.057292),
]

# (y cm, mole fraction of H2O)
X_H2O = [
    (0.24723, 0.071875), (0.40571, 0.079167), (0.55784, 0.084375), (0.71632, 0.13750),
    (0.73534, 0.11667), (0.88114, 0.16563), (0.90650, 0.12813), (1.0523, 0.15938),
    (1.2298, 0.22708), (1.3883, 0.25000), (1.4010, 0.22500), (1.5594, 0.27813),
    (1.5594, 0.34896), (1.9017, 0.48021), (2.0285, 0.52500), (2.0539, 0.50625),
    (2.2187, 0.52917), (2.3518, 0.49063), (2.3708, 0.47500), (2.5103, 0.39375),
    (2.6751, 0.39375), (2.8590, 0.39063), (3.1886, 0.38542), (3.8225, 0.39375),
]

PROFILES = {
    "total_temperature": TOTAL_TEMPERATURE,
    "mach": MACH,
    "X_H2": X_H2,
    "X_H2O": X_H2O,
}
