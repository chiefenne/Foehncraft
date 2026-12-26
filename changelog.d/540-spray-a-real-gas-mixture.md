- **Real-gas mixtures in the low-Mach solver (Spray A, SA5, D317).**
  `[species] equation_of_state = "peng-robinson"` takes the density, the
  enthalpy and the c_p of a mixture of N2, O2, CO2, H2O, AR and n-dodecane
  from the Peng-Robinson equation of state at the operating pressure, the
  equation the droplet surface already uses (`k_ij` sets the interaction
  parameters). A species that diffuses carries its partial enthalpy. Liquid
  n-dodecane that evaporates in a box lies on the adiabatic mixing line of
  the same equation. A steady jet of
  supercritical n-dodecane is twice as dense as the ideal gas says and
  cools to 683 K, below both streams. New case `fuel_jet_supercritical.toml`, one check
  command (`tools/check/real_gas_mixture.py`).
