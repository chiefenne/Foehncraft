### Fixed

- A static-pressure outlet with backflow no longer lets the energy equation run away in conjugate cases: an outlet takes a `temperature` for the flow that enters through it (`[boundary.<outlet>.energy] temperature = ...`). Without one, it uses the lagged cell value. Any other energy key at an outlet is refused (THM003).
