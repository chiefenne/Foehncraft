- **ECN Spray A against its measurements (SA6).** New case `spray_a.toml`:
  the inert diesel reference spray (n-dodecane at 150 MPa into gas at 900 K
  and 22.8 kg/m³) for 1.4 ms with everything built for it: the
  Peng-Robinson droplet surface, distorted drops, drop collisions, the
  liquid that takes its room from the gas and the exchange over a sphere.
  Liquid length 10.4 mm (measured 10.0 and 11.1 mm by two methods), vapour
  penetration 54.1 mm at 1.4 ms (measured 55.1 and 53.8 mm); the fuel on the
  axis is right at 20 mm and 15 to 24 % too lean from 25 mm on.
  `python3 -m tools.plot.spray_a` downloads the measured data and draws the
  comparison; one check command (`tools/check/spray_a.py`).
