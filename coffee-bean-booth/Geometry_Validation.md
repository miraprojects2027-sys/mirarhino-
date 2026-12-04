# Geometry validation

- Rhino 8 archive reopened with openNURBS in millimeters. All 49 stored objects passed geometry validity. The exterior is a single editable NURBS surface, degree 5 × 5, with 60 × 89 control points.
- All non-boundary knots of the exterior are simple. This gives C4 parametric continuity at the internal knot lines, including across the recessed groove, wherever the surface is regular. A 501 × 601 grid found a nonzero surface Jacobian away from the two collapsed side poles. This does not prove global freedom from self-intersection or certify automotive Class A fairness.
- Sampled exterior crossing screen passed: longitudinal X increased monotonically, each transverse section lay in a single X plane, and the sectional polar angle advanced without reversal or a full turn away from the poles. This screen covers the exterior only.
- Peak deviation from the analytic target on that grid was 5.76 mm (RMS 0.65 mm).
- Sampled exterior dimensions W × D × H were 5000.0 × 2500.0 × 2952.0 mm. The flat plinth starts at Z = 0, so the full assembly height is 3000.0 mm. Countertop Z = 1050 mm, thickness 40 mm.
- Corresponding exterior-to-interior points measured 49.4–50.6 mm, median 50.0 mm. These are sampled correspondence distances, not a minimum-wall-thickness analysis.
- Open CASCADE sewed the exterior, lining and two opening returns with 0 free edges and validated the resulting STEP shell solid. STEP re-imported and passed the kernel topology check with 34 solids. In Rhino the four shell faces are separate, with coincident mating edges.
- Preview geometry was tessellated for raster display. The reflection-stripe preview is a software diagnostic. Rhino Zebra and EMap were unavailable on this Linux machine. Counter edge roundovers, exact optical color and installed LED clearances require further local review.
- Branding was redrawn from the image using substitute vector lettering. Placement was projected to the shell. The top and bottom wording match the visible primary lettering. The small founding-date line is omitted.
