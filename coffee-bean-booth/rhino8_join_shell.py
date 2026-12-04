"""Run in Rhino 8 ScriptEditor with Coffee_Bean_Booth_Rhino8.3dm open."""
import Rhino
import scriptcontext as sc

FACE_NAMES = {
    "Continuous molded exterior | degree 5 x 5",
    "Nominal 50 mm inner shell",
    "Upper rounded opening return",
    "Lower rounded opening return",
}

parts = [obj for obj in sc.doc.Objects.GetObjectList(
    Rhino.DocObjects.ObjectType.Surface | Rhino.DocObjects.ObjectType.Brep
) if obj.Name in FACE_NAMES]
if len(parts) != 4 or {part.Name for part in parts} != FACE_NAMES:
    raise ValueError("Open the original booth and keep exactly one of each named shell face.")

breps = [Rhino.Geometry.Brep.TryConvertBrep(part.Geometry) for part in parts]
if any(brep is None for brep in breps):
    raise ValueError("One or more named shell faces could not be converted to Breps.")

joined = Rhino.Geometry.Brep.JoinBreps(breps, sc.doc.ModelAbsoluteTolerance)
if not joined or len(joined) != 1 or not joined[0].IsValid or not joined[0].IsSolid:
    raise ValueError("The four faces did not produce a valid closed shell at the document tolerance.")

attrs = Rhino.DocObjects.ObjectAttributes()
attrs.Name = "Joined Coffee Bean Booth shell"
attrs.LayerIndex = next(part.Attributes.LayerIndex for part in parts
                        if part.Name.startswith("Continuous molded exterior"))
object_id = sc.doc.Objects.AddBrep(joined[0], attrs)
for part in parts:
    sc.doc.Objects.Hide(part.Id, True)
sc.doc.Objects.Select(object_id)
sc.doc.Views.Redraw()
print("The joined shell is a valid Rhino solid. The editable source faces are hidden.")
