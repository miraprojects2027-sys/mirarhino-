import math
import sys
from pathlib import Path
import rhino3dm as r

model = r.File3dm()
model.Settings.ModelUnitSystem = r.UnitSystem.Millimeters
model.Settings.ModelAbsoluteTolerance = 0.1
model.Strings["Design"] = "Coffee bean kiosk | concept derived from supplied image"
model.Strings["Dimensions"] = "Approximate concept scale in millimeters; verify before fabrication."

def layer(name, rgb, glow=False, shine=0):
    material = r.Material()
    material.Name = name
    material.DiffuseColor = (*rgb, 255)
    material.Shine = shine
    if glow:
        material.EmissionColor = (*rgb, 255)
    index = model.Materials.Add(material)
    item = r.Layer()
    item.Name = name
    item.Color = (*rgb, 255)
    item.RenderMaterialIndex = index
    return model.Layers.Add(item), index

def add(geometry, name, style):
    assert geometry.IsValid, name
    attrs = r.ObjectAttributes()
    attrs.Name = name
    attrs.LayerIndex, attrs.MaterialIndex = style
    attrs.MaterialSource = r.ObjectMaterialSource.MaterialFromObject
    model.Objects.Add(geometry, attrs)

bronze = layer("01 Bronze shell", (110, 52, 30), shine=65)
crease = layer("02 Coffee bean crease", (58, 26, 15), shine=24)
oak = layer("03 Timber lining", (115, 64, 33))
stone = layer("04 Stone countertop", (221, 191, 158))
led = layer("05 Warm LED strips", (255, 161, 61), glow=True)
black = layer("06 Equipment and base", (36, 33, 32))
steel = layer("07 Brushed metal", (159, 155, 148), shine=75)
cream = layer("08 Cups and sign", (239, 216, 178))
P = r.Point3d

def mesh_from(pts, faces):
    mesh = r.Mesh()
    for vertex in pts:
        mesh.Vertices.Add(*vertex)
    for face in faces:
        mesh.Faces.AddFace(*face)
    mesh.Normals.ComputeNormals()
    mesh.Compact()
    return mesh

def patch(name, style, surface, nu, nv, thickness):
    points = [surface(i/nu, j/nv, t) for t in (0, thickness)
              for i in range(nu+1) for j in range(nv+1)]
    stride = nv+1
    count = (nu+1)*stride
    faces = []
    for i in range(nu):
        for j in range(nv):
            a = i*stride+j
            f = (a, a+1, a+stride+1, a+stride)
            faces.extend((f, tuple(count+k for k in reversed(f))))
    boundary = ([j for j in range(nv+1)] +
                [i*stride+nv for i in range(1,nu+1)] +
                [nu*stride+j for j in range(nv-1,-1,-1)] +
                [i*stride for i in range(nu-1,0,-1)])
    for a,b in zip(boundary, boundary[1:]+boundary[:1]):
        faces.append((b,a,a+count,b+count))
    mesh = mesh_from(points, faces)
    assert mesh.IsClosed, name
    add(mesh, name, style)

def section(u):
    x = 2750*u
    scale = math.sqrt(1-u*u)
    middle = 1510 + 85*u
    low = math.asin(max(-.95, min(.05, (1060-middle)/(1470*scale))))
    top = .59 + .15*math.sin(2.7*u) + .12*math.exp(-((u-.67)/.25)**2)
    return x, scale, middle, low, top

def skin(u, theta, inset=0, dent=True):
    x, scale, middle, _, top = section(u)
    groove_theta = top + .10 + .83/(1+math.exp(-7*(u+.25)))
    taper = max(0, 1-(abs(u)/.95)**6)
    depression = 66*taper*math.exp(-((theta-groove_theta)/.045)**2) if dent else 0
    return (x, 45*u*u-1390*scale*math.cos(theta)+(inset+depression)*math.cos(theta),
            middle+(1470*scale-inset-depression)*math.sin(theta))

def shell(a, b, t, inset):
    u = .999*math.sin((a*2-1)*math.pi/2)
    _, _, _, low, top = section(u)
    fade = min(1, (1-abs(u))/.045)
    mid = (top+low)/2
    lower = mid+(low-mid)*fade
    upper = mid+(top-mid)*fade
    angles = {"upper": (upper, 2.8), "rear": (2.8, 3.7), "lower": (3.7, lower+math.tau)}
    start,end = angles[t]
    return skin(u, start+(end-start)*b, inset)

for name, which in [("Upper canopy", "upper"), ("Rear shell", "rear"), ("Lower apron", "lower")]:
    patch(name, bronze, lambda a,b,t: shell(a,b,which,t), 160, 92, 34)

def tube(name, style, points, radius):
    vertices = []
    for i, (x,y,z) in enumerate(points):
        a = points[max(0,i-1)]
        b = points[min(len(points)-1,i+1)]
        tangent = r.Vector3d(*(b[k]-a[k] for k in range(3)))
        tangent.Unitize()
        axis = r.Vector3d.CrossProduct(tangent, r.Vector3d(0,0,1))
        if not axis.Unitize():
            axis = r.Vector3d(1,0,0)
        vertical = r.Vector3d.CrossProduct(tangent,axis)
        for j in range(10):
            theta = j*math.tau/10
            co, si = radius*math.cos(theta), radius*math.sin(theta)
            vertices.append((x+axis.X*co+vertical.X*si, y+axis.Y*co+vertical.Y*si,
                             z+axis.Z*co+vertical.Z*si))
    faces = [(10*i+j,10*i+(j+1)%10,10*(i+1)+(j+1)%10,10*(i+1)+j)
             for i in range(len(points)-1) for j in range(10)]
    last = 10*(len(points)-1)
    faces.extend((0,j+1,j) for j in range(1,9))
    faces.extend((last,last+j,last+j+1) for j in range(1,9))
    add(mesh_from(vertices,faces),name,style)

samples = [i/60 for i in range(-57,58)]
tube("Canopy lighting", led,
     [skin(u,section(u)[4]-.014,22,dent=False) for u in samples], 12)
groove = [skin(u,section(u)[4]+.10+.83/(1+math.exp(-7*(u+.25))),-1)
          for u in samples if abs(u)<.91]
tube("Dark seam inside the bean crease", crease, groove, 8)

def counter(a,b,depth):
    u = (a*2-1)*.944
    x,front,z = skin(u,section(u)[3],-29)
    rear = min(front+690, 430*math.sqrt(1-u*u))
    return x, front+(rear-front)*b, z+29-depth

patch("Shaped service countertop",stone,counter,110,12,55)
tube("Counter lighting",led,[(x,y+3,z-58) for x,y,z in
     [counter(i/114,0,0) for i in range(115)]],9)

def box(name, style, x0,x1,y0,y1,z0,z1):
    add(r.BoundingBox(P(x0,y0,z0),P(x1,y1,z1)).ToBrep(),name,style)

def cylinder(name,style,x,y,z,radius,height):
    add(r.Cylinder(r.Circle(P(x,y,z),radius),height).ToBrep(True,True),name,style)

def base(a,b,t):
    theta = (a*2-1)*(math.pi-.0001)
    return ((110+1940*b)*math.cos(theta), (45+875*b)*math.sin(theta), 79-t)

patch("Recessed oval plinth",black,base,120,12,79)
cylinder("Plinth center",black,0,0,0,122,79)
tube("Plinth lighting",led,[(2060*math.cos(i*math.tau/160),
    929*math.sin(i*math.tau/160),67) for i in range(161)],8)
for j in range(-20,21):
    x=j*93
    u=x/2750
    _,s,_,_,top=section(u)
    y=870*s+30*u*u
    box("Timber slat %02d"%(j+21),oak,x-43,x+43,y-45,y,700,min(2270,1450+1050*s*math.sin(top)+430))

box("Rear worktop",stone,-1810,1810,-320,770,1010,1085)
box("Display shelf",oak,-1600,1510,125,750,1780,1830)
box("Espresso machine",black,-850,-30,-660,-145,1090,1550)
box("Espresso face",steel,-826,-54,-679,-655,1230,1510)
box("Drip tray",steel,-820,-60,-757,-575,1120,1150)
for x in (-680,-450,-220):
    cylinder("Group head",steel,x,-630,1190,37,48)
    cylinder("Espresso cup",cream,x,-485,1550,38,75)
box("Grinder body",black,280,510,-595,-320,1090,1450)
cylinder("Grinder hopper",steel,395,-460,1440,80,179)
for x in (60,150):
    for j in range(8):
        cylinder("Stacked cup",cream,x,-660,1090+j*15,35+j*.4,25)
for x in (-1290,-1120,-950,20,175):
    cylinder("Coffee container",black,x,300,1830,49,128)
    cylinder("Container lid",steel,x,300,1958,52,17)
box("Menu board",black,800,1460,200,260,1380,1860)
for i,width in enumerate((360,275,330,255,385)):
    z=1765-i*72
    box("Menu graphic",cream,865,865+width,197,200,z,z+8)
box("Pastry display base",black,1200,1800,-590,-230,1089,1140)
for x in (1230,1765):
    box("Display post",steel,x,x+18,-575,-553,1125,1350)
box("Display upper frame",steel,1200,1800,-570,-548,1348,1364)
for i in range(6):
    cylinder("Pastry",oak,1266+i*83,-435,1140,31,36)

viewport = r.ViewInfo()
viewport.Name = "Kiosk perspective"
vp = viewport.Viewport
vp.SetCameraLocation(P(4400,-10500,3650))
vp.SetCameraDirection(r.Vector3d(-4400,10500,-2160))
vp.SetCameraUp(r.Vector3d(0,0,1))
vp.SetFrustum(-1.3,1.3,-0.75,0.75,3,50000)
model.NamedViews.Add(viewport)

output = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("Coffee-Bean-Kiosk.3dm")
assert model.Write(str(output),7)
saved = r.File3dm.Read(str(output))
assert saved.Settings.ModelUnitSystem == r.UnitSystem.Millimeters
assert len(saved.Layers)==8 and len(saved.Objects)>90
assert all(obj.Geometry.IsValid for obj in saved.Objects)
print(output, len(saved.Objects), "valid objects", len(saved.Layers), "layers")
