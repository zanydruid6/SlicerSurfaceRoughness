# SurfaceRoughness

![SurfaceRoughness cover](Cover.png)

Developed from Master's thesis research at the Computational Biophysics and Imaging Group (CBIG), Tampere University: pancreatic duct surface roughness from iodine contrast micro-CT.

3D Slicer extension to compute surface roughness Ra and Rq from a segmentation or model mesh, show a roughness heatmap scalar, and export metrics to CSV.

Research use only. Not for clinical use, diagnosis, or treatment decisions.

## Method, honest note
Based on the author thesis MATLAB tool DuctRoughnessApp.m in https://github.com/zanydruid6/Surface-Roughness-Analysis . The original Python GUI was lost, so this module was rebuilt in Python from the MATLAB logic.

- Smoothed reference Vs is made by repeated neighbour-average Laplacian smoothing of mesh vertices, default 8 iterations, range 1 to 30, same as MATLAB SpinSmooth default.
- Vertex roughness r = |V - Vs| converted from mm to micrometres.
- Face roughness is the mean of its 3 vertex values. Ra and Rq are area-weighted over faces, same as MATLAB calcMetrics.
- Also reported: Rp, Rv, Rt, Rmax, Rsk, Rku, original and smoothed area, volume, surface to volume ratio, area ratio.
- Heatmap scalar name: Roughness_um, display range 0 to 25 micrometres, same fixed scale idea as MATLAB heatmap.

Limits: result depends on segmentation, mesh resolution, smoothing iterations, and units. Slicer scene units are assumed mm. Validate on your own data before research use. No clinical claim is made.

## Use
1. Load a segmentation or model in 3D Slicer.
2. Open Quantification, Surface Roughness.
3. Select node, set smoothing iterations, Compute roughness.
4. A new model node with Roughness_um heatmap scalar is created.
5. Export CSV for Ra, Rq and other metrics.

## Modules
- SurfaceRoughness: roughness computation, heatmap, CSV export.

## License
MIT, see LICENSE.txt.

## Author
Hafizur Rahman Chowdhury, Medical Physics and Biomedical Instrumentation graduate, Tampere University. Website https://zanydruid6.github.io/

Note: neighbour-average smoothing shrinks open mesh edges, so edge vertices can show higher deviation. Closed segmentation surfaces are preferred.
