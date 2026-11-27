# bubbleplume-integral

Integral (top-hat) model of a gas bubble plume rising from a subsea release to the
sea surface, in the style of Milgram (1983) and Fannelop & Sjoen (1980): water
entrainment, gas expansion with depth (ideal gas, isothermal), no dissolution.
Gives the plume radius and velocity along the water column and, at the surface,
the diameter of the boil, the upwelling velocity and the dome height.

Also included: `single_bubble.py`, rise, expansion, dissolution and current drift
of an isolated methane bubble (low-flow regime, no plume).

```python
import bubbleplume_integral as bp
bp.superficie(mdot=10.0, H=100.0)   # kg/s of methane, water depth in m
# {'D': ~20 m, 'u': ~2.2 m/s, 'h': ~0.25 m, 'Q': ~695 m3/s}
```

Status: early development; code and comments are being translated to English.
Validation cases against published laboratory and field data will be added.

## License

MIT
