# Extracting 3D Realities from 1D Soundings: A SimPEG Workflow for Groundwater, Geotech, and Mining

**Author:** Hosein Moghaddasi — Principal Exploration Geophysicist | Co-Founder, JK Geoscience Partners  
**ORCID:** [0009-0008-0943-3407](https://orcid.org/0009-0008-0943-3407)  
**Original LinkedIn Article:** [Read on LinkedIn](https://www.linkedin.com/pulse/extracting-3d-realities-from-1d-soundings-simpeg-hosein-moghaddasi-yqrne/)  
**Complete Python Implementation:** [`ves_1d_to_3d_simpeg.py`](ves_1d_to_3d_simpeg.py)

---

## The Limitations of the 1D Paradigm

For decades, 1D Vertical Electrical Sounding (VES)—specifically the Schlumberger array—has been widely deployed across groundwater exploration, engineering geophysics, and early-stage mineral exploration. However, the foundational assumption of 1D inversion—that the earth consists of perfectly horizontal, isotropic layers—frequently breaks down in real geological terrains.

When dealing with undulating bedrock topographies, fault zones, or lateral facies changes, 1D layered-earth inversions create smeared boundaries and misleading depth-to-target estimates. Rather than shelving historical VES datasets or immediately mobilizing costly 3D multi-channel arrays, this workflow upcycles intersecting 1D soundings into a **drill-validated 3D resistivity volume** using open-source **SimPEG**.

---

## Workflow Overview (`ves_1d_to_3d_simpeg.py`)

1. **Spatial Georeferencing of Electrodes (A, B, M, N):** Instead of collapsing each spread to a single midpoint, exact 3D `(X, Y, Z)` coordinates are reconstructed for every current (`A, B`) and potential (`M, N`) electrode at every expansion step from recorded azimuths and `AB/2`, `MN/2` spacings.
2. **Adaptive 3D Octree (TreeMesh) Inversion in SimPEG:** Apparent resistivity (`Ro_a`) is converted to normalized potential (`dV/I`) via exact geometric factors and inverted with `dc.Simulation3DNodal` on an adaptive `TreeMesh`.
3. **Robust Outlier Handling & Contact Preservation:** Includes a custom `DirectiveHuberDataReweighting` (`huber_cutoff = 1.5`) to down-weight noisy legacy readings, plus reduced vertical smoothness (`alpha_z = 0.25` vs. `alpha_x = alpha_y = 1.0`) to preserve sharp sub-horizontal contacts such as alluvial cover over resistive bedrock.
4. **Sensitivity Masking & Interactive QA/QC:** Computes 95th-percentile normalized Jacobian sensitivity to eliminate electrode near-field singularities, exports an interactive 3D Plotly HTML model, and launches a 2D slice Jupyter dashboard (`X`, `Y`, `Z` slices across iterations).

![True spatial distribution of electrodes A, B, M, and N at 1:1 scale](1790410576990.png)

*Figure 1: True spatial distribution of current (A, B) and potential (M, N) electrodes at 1:1 scale across the intersecting radial 10-station Schlumberger VES survey (S1–S10), reconstructed from recorded sounding center coordinates, azimuths, and AB/2, MN/2 spacings.*

![Structured Excel input matrix with reconstructed electrode coordinates](1790411401524.png)

*Figure 2: Structured Excel input matrix displaying VES station identifiers, center coordinates (Center_E, Center_N), azimuths, AB/2 and MN/2 spacings, apparent resistivity (Ro_a), and reconstructed electrode coordinates (A_E, A_N, M_E, M_N, N_E, N_N, B_E, B_N) used to drive the 3D SimPEG inversion.*

![Interactive Jupyter 2D slice dashboard at 40 m depth](1790410737770.png)

*Figure 3: Interactive Jupyter QA/QC slice dashboard displaying a horizontal resistivity map slice (Z-Slice) at 40 m depth (Z = -40.0 m, Iteration 4, sensitivity threshold -2.50) across VES stations S1–S10.*

---

## Drill-Validated Results

In the benchmark radial 10-station survey (`S1`–`S10`), the 3D SimPEG model resolved a sharp resistivity gradient at **35–40 m depth**, separating the conductive alluvial aquifer from the underlying resistive bedrock. Mapping the 3D basement topography identified **Station 8 (S8)** as the deepest bedrock depression—and subsequent drilling directly validated the sharp resistivity boundary predicted by the 3D model.

![Horizontal resistivity depth slice at 20 m depth](1790410913527.jpg)

*Figure 4: Horizontal resistivity slice at 20 m depth (35–155 Ω·m color scale) from the 3D SimPEG inversion across VES stations S1–S10, revealing widespread conductive alluvial cover (~55–75 Ω·m) around stations 7 and 9.*

![Horizontal resistivity depth slice at 35 m depth](1790410929465.jpg)

*Figure 5: Horizontal resistivity slice at 35 m depth (35–155 Ω·m color scale) capturing the sharp transition from conductive alluvial aquifer sediments to rising resistive bedrock (135–155 Ω·m) across the east, north, and south margins while stations 7 and 8 remain conductive.*

![Horizontal resistivity depth slice at 50 m depth](1790410940889.jpg)

*Figure 6: Horizontal resistivity slice at 50 m depth (35–155 Ω·m color scale) showing dominant resistive bedrock (135–155 Ω·m) across most of the survey area, with the deepest remaining low-resistivity anomaly localized near station 8 (S8).*

---

## Crucial Prerequisites for 3D Upcycling

You cannot turn any random set of isolated 1D soundings into a reliable 3D model. Two field prerequisites must be satisfied in the legacy dataset:

1. **Recorded Azimuths:** The exact orientation (azimuth) and center-point coordinates of every sounding must be known to reconstruct true `(X, Y, Z)` positions of all `A, B, M, N` electrodes.
2. **Reasonable Intersecting Density:** Sounding lines must physically cross-cut and overlap across multiple azimuths (e.g., a radial or intersecting grid) to provide multi-directional 3D current sensitivity.

---

## Broad Applications

- **Mineral Exploration:** Mapping post-mineral alluvial/volcanic cover thickness over porphyry copper or epithermal targets, and delineating structurally complex shear zones.
- **Hydrogeology & Geotech:** Resolving undulating bedrock topography, paleochannels, and aquifer thickness from archived VES campaigns.

---

## Author & B2B Consulting

**Hosein Moghaddasi** — Principal Exploration Geophysicist | Co-Founder, **JK Geoscience Partners** (Regional Hub: Muscat, Oman · Remote Worldwide).  
- **Email:** moghaddasihosein64@gmail.com  
- **LinkedIn:** [Hosein Moghaddasi](https://www.linkedin.com/in/hosein-moghaddasi/)  
- **ORCID:** [0009-0008-0943-3407](https://orcid.org/0009-0008-0943-3407)
- **Website:** [https://hoseinmoghaddasi.github.io](https://hoseinmoghaddasi.github.io)
