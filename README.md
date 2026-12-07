****# LNC-CB: Loss-Noise Coupled Capacity-BER model for OWC and FSO links

Solution repository for the CPE 505 group report **"Optical Wireless Communications (OWC) and Free-Space Optics (FSO): Architectures, Channel Modeling, and an Integrated Loss-BER Capacity Framework"** (Group 9, December 2026).
Supervisor: Prof. (Mrs.) F.M Dahunsi, Computer Engineering.

Group 9: Igili-Andrew Fullness, Adekunle Peter Oluwadarasimi, Anthony Daniel Ugonna, Olatona Excellent Adeolu, Olorungbon Daniel Richard.

## What is here

| Path | Purpose |
| --- | --- |
| `matlab/lnccb_model.m` | Runs the LNC-CB chain, prints the required SNR (Table 11) and maximum range (Table 13), and draws Figure 10. |
| `matlab/lnccb_fig9.m` | Draws the LNC-CB framework diagram (Figure 9). |
| `python/lnccb.py` | Independent Python implementation of Equations 6 to 26, used to cross-check the MATLAB results. |
| `figures/` | Figures produced by the MATLAB code (PDF and PNG). |

## How to run

MATLAB (any recent version; the files are plain function files):

```matlab
lnccb_model   % prints Tables 11 and 13, saves Fig10_LNCCB.png
lnccb_fig9    % saves Fig9_LNCCB_framework.png
```

Python 3 with `numpy` and `scipy`:

```bash
python python/lnccb.py
```

## What the model does

1. **L1 Deterministic loss:** geometric spreading and Kim fog/haze attenuation give the mean detection gain.
2. **L2 Stochastic fading:** gamma-gamma turbulence and pointing error give a moment-matched gamma gain, evaluated at the outage quantile.
3. **L3 Noise:** shot plus thermal noise, with background light.
4. **L4 Limits:** the effective SNR at the outage quantile fixes the highest M-PAM order that meets the BER target, and the maximum range.

## Expected output

Assumed parameters: 1550 nm, 0.1 W, 1 mrad divergence, 10 cm receive aperture, 1.25 GHz bandwidth, BER 1e-9, outage 1e-3.
Maximum range in metres (a search-grid difference can move a value by 1 m):

| Weather | OOK | 4-PAM | 8-PAM | 16-PAM |
| --- | --- | --- | --- | --- |
| Clear | 1717 | 1423 | 1206 | 1018 |
| Haze | 1966 | 1608 | 1344 | 1116 |
| Fog | 652 | 556 | 484 | 423 |

Required SNR at BER 1e-9: 15.6, 25.0, 32.3 and 38.9 dB for 2, 4, 8 and 16 levels.

## Important note

All results are analytical evaluations with assumed parameter values. They are illustrative and are not measurements or network simulations.
****
