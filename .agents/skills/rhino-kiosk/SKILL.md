---
name: rhino-kiosk
description: Turn a kiosk reference image into an editable Rhino 3DM concept, including organic shell modeling, service openings, counters, equipment, materials, lighting details, and validation.
---

# Rhino kiosk modeling

- Read the reference for silhouette, service opening, finishes, and equipment. Identify assumed dimensions and unseen sides. Use millimeters by default.
- On Linux use McNeel's rhino3dm Python package to write and reopen the 3DM. Prefer analytic Breps for boxes and cylinders, and closed meshes for the sampled organic shell in this generator.
- Keep canopy, apron, rear, trim, countertop, furniture, equipment, and finishes individually editable. Group related parts in named layers and give geometry descriptive names.
- In desktop Rhino, use Rendered display for material review. For individually lit surfaces configure Rhino Render lights and exposure and use the emissive LED strips as visible fixtures. Check silhouette, seams, interior clearance, and counter heights from multiple views.
- Use Grasshopper or SubD in Rhino when the organic shell needs parametric controls or a native editable SubD rebuild. The supplied generator provides adjustable Python parameters and exports mesh shells.
- Reopen the written 3DM with rhino3dm and check units, object validity, closed shell meshes, layer and material assignments, and the named view. Treat the result as a concept until dimensions and required clearances are verified.

## Reproduce the coffee bean kiosk

From the repository root, create a Python virtual environment and install `rhino3dm==8.35.0`. Run the following using that environment's Python.

```sh
python .agents/skills/rhino-kiosk/scripts/make_kiosk.py Coffee-Bean-Kiosk.3dm
```
