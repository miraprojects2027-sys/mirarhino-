# Coffee Bean Booth

Open `Coffee_Bean_Booth_Rhino8.3dm` in Rhino 8. The model is in millimeters. The dark chocolate shell, empty lining, floor, cream service counter, warm LED geometry and raised lettering have separate layers. The groove is formed by the exterior surface itself. Its hidden layer holds a centerline for reference. The reference layer is reserved for the original image, which is not embedded.

| File | Purpose |
| --- | --- |
| Coffee_Bean_Booth_Rhino8.3dm | Editable Rhino 8 model with brown exterior |
| Coffee_Bean_Booth_Inspection.3dm | Texture-free gray exterior for highlight inspection |
| Coffee_Bean_Booth.step | BRep exchange model with sewn shell solid |
| generate_booth.py | Rebuilds both Rhino variants, STEP and the previews |
| rhino8_join_shell.py | Optional Rhino 8 ScriptEditor helper that joins and checks the four native shell faces |
| Geometry_Validation.md | Measured results and outstanding checks |
| previews/ | Six model views and a reflection-stripe diagnostic |

## Inspect in Rhino 8

1. Open the inspection file. Use the named **Front**, **Rear**, **Left**, **Right**, **Top** and **Perspective** views. Hide the counter, LEDs and logo while checking exterior reflections.
2. Select the exterior surface. Run `_Zebra` and rotate the model slowly. Look for smooth stripe flow through the recessed groove and through the adjoining shoulder. Repeat with `_EMap` and a high-contrast studio environment. The included reflection preview is a separate numerical rendering from Linux.
3. To check the native shell assembly, select the exterior, lining and two opening-return surfaces and run `_Join`. Then run `_Check` and `_ShowEdges` with **Naked edges** and **Non-manifold edges**. The equivalent STEP assembly was successfully sewn in Open CASCADE. The Rhino join and analysis commands still need to be run locally.
4. The standalone countertop has rounded plan corners and a flat work surface. To add a top/bottom edge roundover in Rhino, run `_FilletEdge` on the counter with a small radius such as 3 mm and inspect the resulting solid. The 3DM upper LED is an open sweep surface at the two ends. The STEP sweep includes its caps.

## Regenerate

Use Python 3.12, a C++ compiler for previews and a local copy of DejaVu Sans Bold. The generator uses openNURBS via McNeel's rhino3dm library and Open CASCADE for STEP.

```sh
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install rhino3dm==8.35.0 numpy==2.5.5 scipy==1.18.1 cadquery-ocp-novtk==7.9.3.1.1 Pillow==13.0.0 fonttools
OPENBLAS_NUM_THREADS=1 python generate_booth.py --output ./build --font /usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf
```

Edit the dimension constants at the beginning of the generator, then regenerate and revisit the validation report. Changes to overall proportions may require adjustments to the counter and logo placement. Logo lettering is an editable reconstruction from the supplied view using a substitute typeface. Official brand artwork can replace it on the logo layer.

The nominal 50 mm shell is a geometric concept. Fabrication still requires local review of mounting, shell offsets, tolerances and installed LED clearances.
