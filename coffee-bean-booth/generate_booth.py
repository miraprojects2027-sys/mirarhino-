"""Generate matching openNURBS and STEP geometry in millimeters."""
import argparse
from pathlib import Path
from math import pi

import numpy as np
import rhino3dm as rh
from scipy.interpolate import BSpline
from scipy.optimize import root
from fontTools.ttLib import TTFont
from fontTools.pens.basePen import BasePen
from OCP.gp import gp_Pnt, gp_Vec
from OCP.TColgp import TColgp_Array2OfPnt, TColgp_Array1OfPnt
from OCP.TColStd import TColStd_Array1OfReal, TColStd_Array1OfInteger
from OCP.Geom import Geom_BSplineSurface, Geom_BezierCurve
from OCP.BRep import BRep_Builder, BRep_Tool
from OCP.BRepBuilderAPI import (
    BRepBuilderAPI_MakeEdge, BRepBuilderAPI_MakeFace, BRepBuilderAPI_MakeWire,
    BRepBuilderAPI_MakeSolid, BRepBuilderAPI_Sewing,
)
from OCP.BRepPrimAPI import BRepPrimAPI_MakePrism
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepLib import BRepLib
from OCP.STEPControl import STEPControl_Writer, STEPControl_Reader, STEPControl_AsIs
from OCP.IFSelect import IFSelect_RetDone
from OCP.TopoDS import TopoDS, TopoDS_Compound
from OCP.TopAbs import TopAbs_SOLID
from OCP.TopExp import TopExp_Explorer

WIDTH, HEIGHT, DEPTH = 5000, 3000, 2500
COUNTER_Z, COUNTER_T = 1050, 40
SHELL_T, LED_W, LOGO_D, LOGO_T = 50, 15, 650, 10
DEG = 5
BASE_FLATTEN = HEIGHT*.153
PIX = np.array([0., 0., 1.])
OUTPUT = Path(__file__).resolve().parent

def unit(a):
    return a / np.maximum(np.linalg.norm(a, axis=-1, keepdims=True), 1e-30)

def opening(u):
    angle = pi*(u-.5)
    x = np.sin(angle)
    radius = np.cos(angle)
    center = HEIGHT*(.493 + .049*x + .022*x*x)
    top = .31 + .10*np.sin(2.8*x-.18) + .10*np.exp(-((x-.64)/.28)**2)
    raw_counter = BASE_FLATTEN+(COUNTER_Z-112)*(HEIGHT*1.01-BASE_FLATTEN)/(HEIGHT-48)
    ratio = (raw_counter-center)/(HEIGHT*.49*np.maximum(radius, .006))
    # Rounded service corners turn toward the side poles as the section contracts.
    lower = np.arcsin(-.936 + np.logaddexp(0, (ratio+.936)*8)/8)
    return x, radius, center, top, lower

def unscaled(u, v):
    x, s, center, top, lower = opening(u)
    theta = top + (2*pi+lower-top)*v
    path = top + .12 + 1.30/(1+np.exp(-5.6*(x+.23)))
    groove_depth = WIDTH*.024*s**1.5 * np.exp(-((theta-path)/.164)**2)
    y = DEPTH*(.037*x + .018*x*x) + (-DEPTH*.50*(1-.12*x)*s+groove_depth)*np.cos(theta)
    z = center+(HEIGHT*.49*(1+.035*x)*s-groove_depth)*np.sin(theta)
    # Smooth flattening into the plinth zone.
    minimum = BASE_FLATTEN
    z = minimum+np.logaddexp(0,(z-minimum)/52)*52
    return np.stack((WIDTH*.5*x+np.zeros_like(v), y, z), axis=-1)

grid = np.linspace(0,1,401)
reference = unscaled(grid[:,None],grid[None,:])
SCALE = np.array([1., DEPTH/np.ptp(reference[:,:,1]), (HEIGHT-48)/np.ptp(reference[:,:,2])])
ORIGIN = np.array([0., np.mean([reference[:,:,1].min(),reference[:,:,1].max()]),
                   reference[:,:,2].min()-48/SCALE[2]])

def outer(u,v):
    return (unscaled(u,v)-ORIGIN)*SCALE

def inner(u,v):
    # Derive an inward normal from the exterior and blend to the axial normal at the poles.
    h=1e-5
    t=np.clip(u,h,1-h)
    du=outer(t+h,v)-outer(t-h,v)
    dv=outer(t,v+h)-outer(t,v-h)
    n=unit(np.cross(du,dv))
    return outer(u,v)-SHELL_T*n

def knots(internal=(), degree=DEG):
    return np.array([0.]*(degree+1)+list(internal)+[1.]*(degree+1))

KU=knots(np.r_[np.linspace(.02,.27,8),np.linspace(.285,.67,37),np.linspace(.69,.98,9)])
KV=knots(np.r_[np.linspace(.008,.34,49),np.linspace(.365,.98,34)])

def basis(t,k,d=DEG,order=0):
    return BSpline(k,np.eye(len(k)-d-1),d)(t,nu=order)

def fit(fn, ku=KU,kv=KV):
    u=np.linspace(0,1,201)
    v=np.linspace(0,1,253)
    a,b=basis(u,ku),basis(v,kv)
    data=fn(u[:,None],v[None,:])
    return np.einsum('iu,uvc,jv->ijc',np.linalg.pinv(a),data,np.linalg.pinv(b),optimize=True)

def evaluate(c,ku,kv,u,v,du=0,dv=0):
    return np.einsum('...i,ijc,...j->...c',basis(u,ku,order=du),c,basis(v,kv,order=dv))

def ocp_knots(k):
    values, count=np.unique(k,return_counts=True)
    a,b=TColStd_Array1OfReal(1,len(values)),TColStd_Array1OfInteger(1,len(values))
    for i,(v,n) in enumerate(zip(values,count),1):
        a.SetValue(i,float(v))
        b.SetValue(i,int(n))
    return a,b

def surface(c,ku,kv):
    m,n=c.shape[:2]
    s=rh.NurbsSurface.Create(3,False,DEG+1,DEG+1,m,n)
    poles=TColgp_Array2OfPnt(1,m,1,n)
    for i in range(m):
        for j in range(n):
            p=tuple(c[i,j])
            s.Points[i,j]=rh.Point4d(*p,1.)
            poles.SetValue(i+1,j+1,gp_Pnt(*p))
    for i,k in enumerate(ku[1:-1]):
        s.KnotsU[i]=float(k)
    for i,k in enumerate(kv[1:-1]):
        s.KnotsV[i]=float(k)
    u,um=ocp_knots(ku)
    v,vm=ocp_knots(kv)
    geom=Geom_BSplineSurface(poles,u,v,um,vm,DEG,DEG)
    return s,BRepBuilderAPI_MakeFace(geom,.00001).Face()

def cad_curve(points):
    p=TColgp_Array1OfPnt(1,len(points))
    for i, xyz in enumerate(points,1):
        p.SetValue(i,gp_Pnt(*xyz))
    return BRepBuilderAPI_MakeEdge(Geom_BezierCurve(p)).Edge()

def prism(loops, normal, height):
    paths, wires=[],[]
    for loop in loops:
        poly=rh.PolyCurve()
        wire=BRepBuilderAPI_MakeWire()
        for pts in loop:
            poly.Append(rh.NurbsCurve.Create(False,len(pts)-1,[rh.Point3d(*p) for p in pts]))
            wire.Add(cad_curve(pts))
        paths.append(poly)
        wires.append(wire.Wire())
    face=BRepBuilderAPI_MakeFace(wires[0],True)
    for hole in wires[1:]:
        face.Add(hole)
    oc=BRepPrimAPI_MakePrism(face.Face(),gp_Vec(*(normal*height))).Shape()
    origin=np.array(loops[0][0][0])
    y=unit(np.cross(normal,np.array([1.,0.,0.])))
    plane=rh.Plane(rh.Point3d(*origin),rh.Vector3d(*np.cross(y,normal)),rh.Vector3d(*y))
    ext=rh.Extrusion.CreateWithPlane(paths[0],plane,height,True)
    if ext is None:
        raise RuntimeError('Rhino extrusion could not be created')
    for p in paths[1:]:
        p.Transform(rh.Transform.PlaneToPlane(plane,rh.Plane.WorldXY()))
        assert ext.AddInnerProfile(p)
    assert ext.IsSolid
    return ext,oc

def ellipse(a,b,z):
    points=[]
    for i in range(4):
        t=i*pi/2
        p=np.array([np.cos(t),np.sin(t),0.])
        q=np.array([np.cos(t+pi/2),np.sin(t+pi/2),0.])
        scale=np.array([a,b,0.])
        pts=[p,p+.55228475*q,q+.55228475*p,q]
        points.append([pt*scale+[0,0,z] for pt in pts])
    points[-1][-1]=points[0][0]
    return points

class GlyphPen(BasePen):
    def __init__(self,glyphset):
        super().__init__(glyphset)
        self.loops=[]
    def _moveTo(self,p):
        self.loop=[]
        self.start=self.previous=np.array(p)
    def _segment(self,*points):
        pts=[self.previous]+[np.array(p) for p in points]
        if np.linalg.norm(pts[-1]-pts[0])>1e-9 or len(pts)>2:
            self.loop.append(pts)
        self.previous=pts[-1]
    _lineTo=_segment
    _qCurveToOne=_segment
    _curveToOne=_segment
    def _closePath(self):
        if not np.array_equal(self.start,self.previous):
            self._segment(self.start)
        if self.loop:
            self.loops.append(self.loop)
    _endPath=_closePath

def sew(faces,tolerance=.002,solid=True):
    sewing=BRepBuilderAPI_Sewing(tolerance)
    for face in faces:
        sewing.Add(face)
    sewing.Perform()
    result=sewing.SewedShape()
    if solid:
        assert sewing.NbFreeEdges()==0, sewing.NbFreeEdges()
        result=BRepBuilderAPI_MakeSolid(TopoDS.Shell_s(result)).Solid()
        BRepLib.OrientClosedSolid_s(result)
    return result,sewing

PALETTE=[
 ('00_Reference_Image',(170,170,170)), ('01_Construction_Curves',(96,117,126)),
 ('02_Exterior_Shell',(83,43,31)), ('03_Interior_Shell',(65,36,29)),
 ('04_Bean_Groove',(111,132,142)), ('05_Service_Opening',(83,43,31)),
 ('06_Countertop',(233,219,193)), ('07_Upper_LED_Strip',(255,198,142)),
 ('08_Base_LED_Strip',(255,198,142)), ('09_Logo',(239,220,180)),
 ('10_Floor_and_Base',(62,40,34))]

def generate(folder,font):
    folder.mkdir(parents=True,exist_ok=True)
    model=rh.File3dm()
    model.Settings.ModelUnitSystem=rh.UnitSystem.Millimeters
    model.Settings.ModelAbsoluteTolerance=.01
    layer_ids=[]
    materials=[]
    for i,(name,color) in enumerate(PALETTE):
        mat=rh.Material()
        mat.Name=name
        mat.DiffuseColor=(*color,255)
        mat.Shine=65 if i==2 else 22
        if i in (7,8):
            mat.EmissionColor=(*color,255)
        materials.append(model.Materials.Add(mat))
        layer=rh.Layer()
        layer.Name=name
        layer.Color=(*color,255)
        layer.RenderMaterialIndex=materials[-1]
        layer.Visible=i not in (0,1,4)
        layer_ids.append(model.Layers.Add(layer))

    items=[]
    display=[]
    def add(g,oc,name,layer,insert=True):
        assert g.IsValid,name
        a=rh.ObjectAttributes()
        a.Name=name
        a.LayerIndex=layer_ids[layer]
        a.MaterialIndex=materials[layer]
        a.MaterialSource=rh.ObjectMaterialSource.MaterialFromObject
        model.Objects.Add(g,a)
        if oc:
            display.append((oc,layer))
        if oc and insert:
            items.append((name,oc))

    c=fit(outer)
    ci=fit(inner)
    for i,u in ((0,0.),(-1,1.)):
        p=outer(np.array(u),np.array(0.))
        c[i,:,:]=p
        ci[i,:,:]=p+np.array([SHELL_T if i==0 else -SHELL_T,0.,0.])
    sample=np.linspace(0,1,501)
    test_basis=basis(sample,KU)
    test_v=basis(sample,KV)
    lengths=np.einsum('ui,ij,vj->uv',test_basis,c[:,:,2],test_v,optimize=True)
    low, high=lengths.min(),lengths.max()
    for controls in (c,ci):
        controls[:,:,2]=48+(controls[:,:,2]-low)*(HEIGHT-48)/(high-low)
    ext,b=surface(c,KU,KV)
    inside,bi=surface(ci,KU,KV)
    add(ext,b,'Continuous molded exterior | degree 5 x 5',2,False)
    add(inside,bi,'Nominal 50 mm inner shell',3,False)
    faces=[b,bi]
    for j,name in [(0,'Upper rounded opening return'),(-1,'Lower rounded opening return')]:
        # A quintic Bézier section bridges exact outer and inner edge curves.
        g=np.zeros((len(c),6,3))
        g[:,0],g[:,5]=c[:,j],ci[:,j]
        step=1 if j==0 else -1
        outside_t=unit(c[:,j]-c[:,j+step])
        inside_t=unit(ci[:,j]-ci[:,j+step])
        outside_t[[0,-1]]=0
        inside_t[[0,-1]]=0
        g[:,1]=g[:,0]+13*outside_t
        g[:,2]=g[:,0]+29*outside_t
        g[:,4]=g[:,5]+13*inside_t
        g[:,3]=g[:,5]+29*inside_t
        for pole in (0,-1):
            g[pole]=np.linspace(g[pole,0],g[pole,5],6)
        rim,br=surface(g,KU,knots())
        add(rim,br,name,5,False)
        faces.append(br)
    shell,sewing=sew(faces,tolerance=.008)
    items.append(('Sewn outer shell, lining and opening returns',shell))

    def outline(a,b,z,layer,name,height):
        p,brep=prism([ellipse(a,b,z)],PIX,height)
        add(p,brep,name,layer)
    outline(WIDTH*.350,DEPTH*.309,0,10,'Flat-bottomed oval plinth',48)
    outline(WIDTH*.320,DEPTH*.267,105,10,'Interior floor',38)

    # Horizontal counter, with round plan corners drawn using tangent cubics.
    z=COUNTER_Z-COUNTER_T
    # Fit the horizontal front plan to the actual lower aperture edge.
    x_start,x_end=-WIDTH*.455,WIDTH*.438
    t=np.linspace(0,1,71)
    x=x_start+(x_end-x_start)*t
    u=.5+np.arcsin(2*x/WIDTH)/pi
    y=evaluate(c,KU,KV,u,1.)[:,1]-37
    t_fit=np.column_stack(((1-t)**5,5*t*(1-t)**4,10*t*t*(1-t)**3,
                          10*t**3*(1-t)**2,5*t**4*(1-t),t**5))
    y_controls=np.linalg.lstsq(t_fit,y,rcond=None)[0]
    front=[np.array([xi,yi,z]) for xi,yi in zip(np.linspace(x_start,x_end,6),y_controls)]
    p=lambda x,y:np.array([x,y,z])
    yl,yr=front[0][1],front[-1][1]
    rear=-DEPTH*.074
    plan=[
        front,
        [front[-1],p(x_end+70,yr+50),p(x_end+38,yr+147),p(x_end-84,rear)],
        [p(x_end-84,rear),p(x_end-260,rear+67),p(x_start+370,rear+67),p(x_start+160,rear)],
        [p(x_start+160,rear),p(x_start+44,rear-36),p(x_start-70,yl+65),front[0]]
    ]
    ex,oc=prism([plan],PIX,COUNTER_T)
    add(ex,oc,'Cream countertop | flat working surface',6)

    def on_shell(u,v=0.,offset=0.):
        p=evaluate(c,KU,KV,u,v)
        n=unit(np.cross(evaluate(c,KU,KV,u,v,du=1),evaluate(c,KU,KV,u,v,dv=1)))
        return p+offset*n

    # Separate top strip follows the exact exterior edge, 14 mm behind it.
    # The capped sweep is assembled from spline patches with matching end edges.
    led_ku=knots(np.linspace(.045,.955,24))
    led_kv=knots(np.linspace(.06,.94,14))
    def led_surface(a,v):
        u=.113+a*.774
        p=on_shell(u,0.)
        tang=unit(evaluate(c,KU,KV,u,0.,du=1))
        across=unit(evaluate(c,KU,KV,u,0.,dv=1))
        normal=unit(np.cross(tang,across))
        r=LED_W/2
        return p[:,None,:]-13*normal[:,None,:]-20*across[:,None,:]+r*(
            np.cos(2*pi*v)[...,None]*normal[:,None,:]+
            np.sin(2*pi*v)[...,None]*across[:,None,:])
    def strip(a,v):
        return led_surface(a[:,0],v)
    lc=fit(strip,led_ku,led_kv)
    lc[:,-1]=lc[:,0]
    led,ledface=surface(lc,led_ku,led_kv)
    add(led,ledface,'Upper warm-white inset 15 mm strip',7)
    # Cap the STEP sweep using exact boundary isocurves.
    lgeom=BRep_Tool.Surface_s(ledface)
    capfaces=[]
    for u in (0.,1.):
        wire=BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(lgeom.UIso(u)).Edge()).Wire()
        cap=BRepBuilderAPI_MakeFace(wire,True)
        if cap.IsDone():
            capfaces.append(cap.Face())
    if len(capfaces)==2:
        ls,_=sew([ledface,*capfaces],.01)
        items[-1]=('Upper LED with end caps',ls)

    floor_loop=ellipse(WIDTH*.351,DEPTH*.311,14)
    inner_loop=ellipse(WIDTH*.351-LED_W,DEPTH*.311-LED_W,14)
    inner_loop=[list(reversed(seg)) for seg in reversed(inner_loop)]
    ex,oc=prism([floor_loop,inner_loop],PIX,LED_W)
    add(ex,oc,'Continuous warm-white base LED',8)

    add.step_item=lambda name,shape: items.append((name,shape))
    logo(model,add,c, font)

    def guide(name, layer, points):
        a=rh.ObjectAttributes()
        a.Name=name
        a.LayerIndex=layer_ids[layer]
        model.Objects.AddPolyline([rh.Point3d(*p) for p in points],a)
    for u in (.18,.35,.50,.65,.82):
        guide('Transverse construction section',1,on_shell(np.full(65,u),np.linspace(0,1,65)))
    u=np.linspace(.05,.95,151)
    x,_,_,top,lower=opening(u)
    v=(.12+1.30/(1+np.exp(-5.6*(x+.23))))/(2*pi+lower-top)
    guide('Recessed groove centerline',4,on_shell(u,v))

    views(model)
    model.Strings['Reference']='Coffee Bean Booth, supplied front perspective. Hidden guide layers included.'
    model.Strings['Exterior construction']='One quintic tensor-product NURBS with simple internal knots and integral groove.'
    model.Strings['Shell assembly']='Exterior, interior and two returns have matching edges. Join these 4 faces in Rhino.'
    model.Strings['Rhino analysis']='Use Zebra and EMap on the neutral-gray inspection model.'
    validate_and_export(folder,model,items,display,c,ci,sewing,materials,layer_ids)

def logo(model,add,c,font):
    del model
    center=np.array([WIDTH*.158, HEIGHT*.828])
    def locate(x,z):
        sol=root(lambda uv:evaluate(c,KU,KV,*uv)[[0,2]]-[x,z],[.61,.07])
        assert sol.success and 0<sol.x[1]<.2,(x,z,sol.x)
        p=evaluate(c,KU,KV,*sol.x)
        n=unit(np.cross(evaluate(c,KU,KV,*sol.x,du=1),evaluate(c,KU,KV,*sol.x,dv=1)))
        return p,n

    # Raised bands follow the shell in front elevation, with an actual 10 mm depth.
    kr=knots(np.linspace(.025,.975,39))
    rb=knots()
    u=np.linspace(0,1,241)
    fit_matrix=np.linalg.pinv(basis(u,kr))
    for radius in (LOGO_D/2, LOGO_D*.362):
        width=LOGO_D*.021
        rings=[]
        for rr in (radius,radius-width):
            angle=2*pi*u
            pts=np.array([locate(*(center+rr*np.array([np.cos(t),np.sin(t)])))[0] for t in angle])
            co=fit_matrix@pts
            co[-1]=co[0]
            rings.append(co)
        contours=[rings[0]+[0,1.5,0],rings[1]+[0,1.5,0],
                  rings[1]+[0,1.5-LOGO_T,0],rings[0]+[0,1.5-LOGO_T,0]]
        faces=[]
        for k in range(4):
            a,b=contours[k],contours[(k+1)%4]
            points=np.stack([a*(1-i/5)+b*(i/5) for i in range(6)],axis=1)
            g,oc=surface(points,kr,rb)
            add(g,oc,'Conforming raised logo ring',9,False)
            faces.append(oc)
        # Ring faces have exact common edges and their periodic ends coincide.
        s,_=sew(faces,.01)
        add_ring=s
        # Include the ring as a STEP solid; its four exact faces remain editable in Rhino.
        add.step_item('Conforming raised logo ring',add_ring)

    tt=TTFont(font)
    glyphs=tt.getGlyphSet()
    cmap=tt.getBestCmap()
    def put_segments(name,loops,x,z,theta=0.):
        p,n=locate(x,z)
        right=unit(np.cross(PIX,n))
        up=unit(np.cross(n,right))
        a=np.cos(theta)*right+np.sin(theta)*up
        b=-np.sin(theta)*right+np.cos(theta)*up
        origin=p-2.0*n
        geo=[[[origin+a*xy[0]+b*xy[1] for xy in segment] for segment in loop] for loop in loops]
        ex,oc=prism(geo,n,LOGO_T)
        add(ex,oc,name,9)
    def letters(text,radius,start,end,h):
        if len(text)==1:
            angles=[(start+end)/2]
        else:
            angles=np.linspace(start,end,len(text))
        for ch,t in zip(text,angles):
            if ch==' ':
                continue
            pen=GlyphPen(glyphs)
            glyphs[cmap[ord(ch)]].draw(pen)
            loops=pen.loops
            pts=np.vstack([p for loop in loops for seg in loop for p in seg])
            mid=(pts.max(axis=0)+pts.min(axis=0))/2
            scale=h/tt['head'].unitsPerEm
            def area(loop):
                points=np.array([seg[0] for seg in loop])
                return np.sum(
                    points[:,0]*np.roll(points[:,1],-1)-points[:,1]*np.roll(points[:,0],-1))
            loops.sort(key=lambda loop:abs(area(loop)),reverse=True)
            # TrueType exteriors are clockwise. Normalize for the engraving plane.
            if area(loops[0])<0:
                loops=[[list(reversed(seg)) for seg in reversed(loop)] for loop in loops]
            loops=[[[scale*(p-mid) for p in seg] for seg in loop] for loop in loops]
            x,z=center+radius*np.array([np.cos(t),np.sin(t)])
            put_segments('Logo lettering '+ch,loops,x,z,t-pi/2 if start>end else t+pi/2)
    letters('THE COFFEE BEAN',LOGO_D*.423,np.deg2rad(156),np.deg2rad(24),LOGO_D*.097)
    letters('TEA LEAF',LOGO_D*.418,np.deg2rad(222),np.deg2rad(318),LOGO_D*.107)
    letters('&',0,pi/2,pi/2,LOGO_D*.116)
    def polygon(points):
        arr=np.array(points)*LOGO_D
        return [[list(seg) for seg in zip(arr,np.roll(arr,-1,axis=0))]]
    put_segments('Logo diagonal rule left',polygon([(-.29,-.01),(-.055,-.01),(-.055,.01),(-.29,.01)]),*center, .35)
    put_segments('Logo diagonal rule right',polygon([(.055,-.01),(.29,-.01),(.29,.01),(.055,.01)]),*center,.35)
    def leaf(name,dx,dz,length,height,angle):
        a=np.array([-length/2,0])*LOGO_D
        b=-a
        q=height*LOGO_D
        put_segments(name,[[[a, a+[q,-q],b+[0,-q],b],
                           [b,b+[-q,q],a+[0,q],a]]],
                     *(center+np.array([dx,dz])*LOGO_D),angle)
    leaf('Coffee bean symbol',0,.17,.182,.070,.4)
    leaf('Tea leaf symbol left',-.065,-.17,.126,.042,-.60)
    leaf('Tea leaf symbol right',.076,-.14,.143,.053,.78)

def views(model):
    for name,d in [('Front',(0,-1,0)),('Rear',(0,1,0)),('Left',(-1,0,0)),
                   ('Right',(1,0,0)),('Top',(0,0,1)),('Perspective',(.21,-1,.21))]:
        direction=unit(np.array(d))
        target=np.array([0.,0.,HEIGHT*.5])
        viewport=rh.ViewInfo()
        viewport.Name=name
        vp=viewport.Viewport
        vp.SetCameraLocation(rh.Point3d(*(target+9000*direction)))
        vp.SetCameraDirection(rh.Vector3d(*(-direction)))
        vp.SetCameraUp(rh.Vector3d(*(np.array([0.,1.,0.]) if name=='Top' else PIX)))
        if name!='Perspective':
            vp.ChangeToParallelProjection(True)
            vp.SetFrustum(-WIDTH*.59,WIDTH*.59,-WIDTH*.39,WIDTH*.39,1,25000)
        else:
            vp.ChangeToPerspectiveProjection(9000.,True,50.)
            vp.SetFrustum(-.34,.34,-.22,.22,1,25000)
            model.Views.Add(viewport)
        model.NamedViews.Add(viewport)

def rasterizer():
    import ctypes
    import subprocess
    import tempfile
    import shutil
    compiler=shutil.which('c++')
    if not compiler:
        print('Skipping preview rendering. A C++ compiler is required.')
        return None
    with tempfile.TemporaryDirectory() as tmp:
        src=Path(tmp)/'raster.cpp'
        lib=Path(tmp)/'raster.so'
        src.write_text(r"""#include <algorithm>
#include <cmath>
extern "C" void raster(int w,int h,int count,const double* vertices,
                        const double* colors,float* depth,unsigned char* rgb) {
    for (int i=0;i<count;++i) {
        const double* v=vertices+9*i;
        const double* c=colors+9*i;
        const double ax=v[0], ay=v[1], bx=v[3]-ax, by=v[4]-ay, cx=v[6]-ax, cy=v[7]-ay;
        const double det=bx*cy-by*cx;
        if (std::abs(det)<1e-10) continue;
        int x0=std::max(0,(int)std::floor(std::min({v[0],v[3],v[6]})));
        int x1=std::min(w-1,(int)std::ceil(std::max({v[0],v[3],v[6]})));
        int y0=std::max(0,(int)std::floor(std::min({v[1],v[4],v[7]})));
        int y1=std::min(h-1,(int)std::ceil(std::max({v[1],v[4],v[7]})));
        for (int y=y0;y<=y1;++y) for(int x=x0;x<=x1;++x) {
            const double dx=x+.5-ax, dy=y+.5-ay;
            const double b=(dx*cy-dy*cx)/det, d=(bx*dy-by*dx)/det, a=1-b-d;
            if (a<0 || b<0 || d<0) continue;
            const float z=a*v[2]+b*v[5]+d*v[8];
            const int j=y*w+x;
            if (z<=depth[j]) continue;
            depth[j]=z;
            for (int chan=0;chan<3;++chan)
                rgb[j*3+chan]=(unsigned char)std::clamp(a*c[chan]+b*c[3+chan]+d*c[6+chan],0.,255.);
        }
    }
}
""")
        subprocess.run([compiler,'-O3','-shared','-fPIC','-std=c++17',str(src),'-o',str(lib)],check=True)
        raster=ctypes.CDLL(str(lib)).raster
    ptr=ctypes.c_void_p
    raster.argtypes=[ctypes.c_int,ctypes.c_int,ctypes.c_int,ptr,ptr,ptr,ptr]
    raster.restype=None
    return raster

def previews(folder,display,control):
    from OCP.BRepMesh import BRepMesh_IncrementalMesh
    from OCP.TopAbs import TopAbs_FACE, TopAbs_REVERSED
    from OCP.TopLoc import TopLoc_Location
    from OCP.BRepLib import BRepLib_ToolTriangulatedShape
    from PIL import Image
    raster=rasterizer()
    if raster is None:
        return
    uu=np.linspace(0,1,431)
    vv=np.linspace(0,1,511)
    a,b=basis(uu,KU),basis(vv,KV)
    ad,bd=basis(uu,KU,order=1),basis(vv,KV,order=1)
    cart=lambda au,bv: np.einsum('ui,ijc,vj->uvc',au,control,bv,optimize=True)
    p=cart(a,b)
    n=unit(np.cross(cart(ad,b),cart(a,bd)))
    n[0]=n[1]
    n[-1]=n[-2]
    i,j=np.meshgrid(np.arange(len(uu)-1),np.arange(len(vv)-1),indexing='ij')
    t=np.stack((np.stack((i,j),axis=-1),np.stack((i+1,j),axis=-1),
                np.stack((i+1,j+1),axis=-1),np.stack((i,j+1),axis=-1)),axis=-2)
    t=t[:,:,[0,1,2,0,2,3]].reshape(-1,3,2)
    meshes=[(p[t[:,:,0],t[:,:,1]],n[t[:,:,0],t[:,:,1]],2)]
    for shape,layer in display:
        if layer==2:
            continue
        BRepMesh_IncrementalMesh(shape,3.0,False,.16,True)
        faces=TopExp_Explorer(shape,TopAbs_FACE)
        while faces.More():
            face=TopoDS.Face_s(faces.Current())
            location=TopLoc_Location()
            mesh=BRep_Tool.Triangulation_s(face,location)
            if mesh is not None:
                transform=location.Transformation()
                p=np.array([mesh.Node(i).Transformed(transform).Coord() for i in range(1,mesh.NbNodes()+1)])
                t=np.array([mesh.Triangle(i).Get() for i in range(1,mesh.NbTriangles()+1)])-1
                if len(t):
                    if face.Orientation()==TopAbs_REVERSED:
                        t=t[:,::-1]
                    BRepLib_ToolTriangulatedShape.ComputeNormals_s(face,mesh)
                    if mesh.HasNormals():
                        n=np.array([mesh.Normal(i).Transformed(transform).Coord() for i in range(1,mesh.NbNodes()+1)])[t]
                    else:
                        n=np.repeat(unit(np.cross(p[t[:,1]]-p[t[:,0]],p[t[:,2]]-p[t[:,0]]))[:,None,:],3,axis=1)
                    meshes.append((p[t],n,layer))
            faces.Next()
    triangles=np.concatenate([p for p,_,_ in meshes])
    layer=np.concatenate([np.full(len(p),l) for p,_,l in meshes])
    normals=unit(np.concatenate([n for _,n,_ in meshes]))
    colors=np.array([rgb for _,rgb in PALETTE])[layer]
    preview_dir=folder/'previews'
    preview_dir.mkdir(exist_ok=True)
    options=[('front',(0,-1,.00001)),('rear',(0,1,0)),('left',(-1,0,0)),
             ('right',(1,0,0)),('top',(0,0,1)),('perspective',(.21,-1,.21)),
             ('reflection_stripes',(.08,-1,.17))]
    for name,toward in options:
        view=unit(np.array(toward))
        world_up=np.array([0,1,0]) if name=='top' else PIX
        right=unit(np.cross(world_up,view))
        up=np.cross(view,right)
        raw=triangles@np.stack((right,up,view)).T
        if name=='perspective':
            raw[:,:,:2]*=(10500/(10500-raw[:,:,2]))[:,:,None]
        xy=raw[:,:,:2]
        lo,hi=xy.min(axis=(0,1)),xy.max(axis=(0,1))
        scale=min(1440/(hi[0]-lo[0]),880/(hi[1]-lo[1]))
        xy=(xy-(lo+hi)/2)*np.array([scale,-scale])+[800,490]
        n=normals*np.where(normals@view<0,-1.,1.)[:,:,None]
        reflected=2*(n@view)[:,:,None]*n-view
        if name=='reflection_stripes':
            bands=(.5+.5*np.tanh(2.6*np.cos(21*(reflected@right)+4*(reflected@up))))
            gray=np.where(layer[:,None]==2,39+191*bands,135)
            rgb=np.repeat(gray[:,:,None],3,axis=2)
        else:
            light=unit(np.array([-.35,-.6,.82]))
            lambert=.49+.64*np.maximum(n@light,0.)
            sheen=.22*np.exp(-((reflected@right+.22)/.18)**2)*np.maximum(reflected@up+.18,0.)
            rgb=colors[:,None,:]*lambert[:,:,None]+115*sheen[:,:,None]
            rgb[np.isin(layer,[7,8])]=[255,210,150]
        raw[:,:,:2]=xy
        raw,rgb=np.ascontiguousarray(raw),np.ascontiguousarray(rgb)
        pixels=np.zeros((980,1600,3),np.uint8)
        pixels[:]=[239,238,234]
        depth=np.full((980,1600),-np.inf,np.float32)
        raster(1600,980,len(raw),raw.ctypes.data,rgb.ctypes.data,depth.ctypes.data,pixels.ctypes.data)
        image=Image.fromarray(pixels)
        image.resize((1200,735),Image.Resampling.LANCZOS).save(preview_dir/(name+'.png'))

def validate_and_export(folder,model,items,display,c,ci,sewing,materials,layer_ids):
    problems=[name for name,shape in items if not BRepCheck_Analyzer(shape).IsValid()]
    if problems:
        raise RuntimeError('Invalid STEP geometry: '+', '.join(problems))
    builder=BRep_Builder()
    compound=TopoDS_Compound()
    builder.MakeCompound(compound)
    for _,shape in items:
        builder.Add(compound,shape)
    writer=STEPControl_Writer()
    assert writer.Transfer(compound,STEPControl_AsIs)==IFSelect_RetDone
    step=folder/'Coffee_Bean_Booth.step'
    assert writer.Write(str(step))==IFSelect_RetDone
    reader=STEPControl_Reader()
    assert reader.ReadFile(str(step))==IFSelect_RetDone
    assert reader.TransferRoots()>0
    restored_step=reader.OneShape()
    assert BRepCheck_Analyzer(restored_step).IsValid()
    path=folder/'Coffee_Bean_Booth_Rhino8.3dm'
    assert model.Write(str(path),8)
    saved=rh.File3dm.Read(str(path))
    assert all(x.Geometry.IsValid for x in saved.Objects)
    assert saved.Settings.ModelUnitSystem==rh.UnitSystem.Millimeters
    exterior=next(o.Geometry for o in saved.Objects if o.Attributes.LayerIndex==layer_ids[2])
    check_u=np.linspace(.0001,.9999,501)[:,None]
    check_v=np.linspace(0,1,601)[None,:]
    bu,bv=basis(check_u[:,0],KU),basis(check_v[0],KV)
    fit_points=np.einsum('ui,ijc,vj->uvc',bu,c,bv,optimize=True)
    in_points=np.einsum('ui,ijc,vj->uvc',bu,ci,bv,optimize=True)
    target=outer(check_u,check_v)
    error=np.linalg.norm(fit_points-target,axis=-1)
    thickness=np.linalg.norm(fit_points-in_points,axis=-1)
    up=np.einsum('ui,ijc,vj->uvc',basis(check_u[:,0],KU,order=1),c,bv,optimize=True)
    vp=np.einsum('ui,ijc,vj->uvc',bu,c,basis(check_v[0],KV,order=1),optimize=True)
    magnitude=np.linalg.norm(np.cross(up,vp),axis=-1)
    widths=np.ptp(fit_points,axis=(0,1))
    assert np.all(np.isfinite(magnitude)) and np.min(magnitude)>0
    # Screen the exterior for crossings. Each transverse curve is planar in X;
    # track angle and total sweep about its interior radial center.
    section_x,_,center_z,_,_=opening(check_u)
    axis_y=(DEPTH*(.037*section_x+.018*section_x**2)-ORIGIN[1])*SCALE[1]
    axis_z=(BASE_FLATTEN+52*np.logaddexp(0,(center_z-BASE_FLATTEN)/52)-ORIGIN[2])*SCALE[2]
    phase=np.unwrap(np.arctan2(fit_points[:,:,2]-axis_z,-(fit_points[:,:,1]-axis_y)),axis=1)
    away_from_poles=slice(3,-3)
    min_turn=np.diff(phase[away_from_poles],axis=1).min()
    max_sweep=np.ptp(phase[away_from_poles],axis=1).max()
    assert np.ptp(fit_points[:,:,0],axis=1).max()<1e-6
    assert np.min(up[:,:,0])>0 and min_turn>0 and max_sweep<2*pi
    print("Fit maximum, location, dimensions",error.max(),np.unravel_index(error.argmax(),error.shape),widths,flush=True)
    assert np.max(error)<7
    assert np.max(np.abs(widths-np.array([WIDTH,DEPTH,HEIGHT-48])))<2
    for u,v in ((.1,.13),(.5,.15),(.7,.34),(.9,.9)):
        point=exterior.PointAt(u,v)
        assert np.linalg.norm(np.array([point.X,point.Y,point.Z])-evaluate(c,KU,KV,u,v))<.001
    neutral=saved.Materials[materials[2]]
    neutral.DiffuseColor=(156,156,156,255)
    saved.Layers[layer_ids[2]].Color=(156,156,156,255)
    assert saved.Write(str(folder/'Coffee_Bean_Booth_Inspection.3dm'),8)
    solids=0
    exp=TopExp_Explorer(restored_step,TopAbs_SOLID)
    while exp.More():
        solids+=1
        exp.Next()
    text=f"""# Geometry validation

- Rhino 8 archive reopened with openNURBS in millimeters. All {len(saved.Objects)} stored objects passed geometry validity. The exterior is a single editable NURBS surface, degree {DEG} × {DEG}, with {c.shape[0]} × {c.shape[1]} control points.
- All non-boundary knots of the exterior are simple. This gives C4 parametric continuity at the internal knot lines, including across the recessed groove, wherever the surface is regular. A 501 × 601 grid found a nonzero surface Jacobian away from the two collapsed side poles. This does not prove global freedom from self-intersection or certify automotive Class A fairness.
- Sampled exterior crossing screen passed: longitudinal X increased monotonically, each transverse section lay in a single X plane, and the sectional polar angle advanced without reversal or a full turn away from the poles. This screen covers the exterior only.
- Peak deviation from the analytic target on that grid was {np.max(error):.2f} mm (RMS {np.sqrt(np.mean(error**2)):.2f} mm).
- Sampled exterior dimensions W × D × H were {widths[0]:.1f} × {widths[1]:.1f} × {widths[2]:.1f} mm. The flat plinth starts at Z = 0, so the full assembly height is {fit_points[:,:,2].max():.1f} mm. Countertop Z = {COUNTER_Z} mm, thickness {COUNTER_T} mm.
- Corresponding exterior-to-interior points measured {np.min(thickness):.1f}–{np.max(thickness):.1f} mm, median {np.median(thickness):.1f} mm. These are sampled correspondence distances, not a minimum-wall-thickness analysis.
- Open CASCADE sewed the exterior, lining and two opening returns with {sewing.NbFreeEdges()} free edges and validated the resulting STEP shell solid. STEP re-imported and passed the kernel topology check with {solids} solids. In Rhino the four shell faces are separate, with coincident mating edges.
- Preview geometry was tessellated for raster display. The reflection-stripe preview is a software diagnostic. Rhino Zebra and EMap were unavailable on this Linux machine. Counter edge roundovers, exact optical color and installed LED clearances require further local review.
- Branding was redrawn from the image using substitute vector lettering. Placement was projected to the shell. The top and bottom wording match the visible primary lettering. The small founding-date line is omitted.
"""
    (folder/'Geometry_Validation.md').write_text(text)
    previews(folder,display,c)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=OUTPUT)
    parser.add_argument('--font',type=Path,default=Path('/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf'))
    args=parser.parse_args()
    generate(args.output,args.font)
