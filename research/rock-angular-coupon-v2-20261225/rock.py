import bpy,numpy as np,math,time,json,hashlib
from pathlib import Path
from mathutils import Vector
D=Path(__file__).resolve().parent;t0=time.monotonic();assert not (D/'prototype.png').exists()
bpy.ops.wm.read_factory_settings(use_empty=True);s=bpy.context.scene;rng=np.random.default_rng(2026122528)
def area(p):
 p=np.asarray(p)
 return .5*float(np.sum(p[:,0]*np.roll(p[:,1],-1)-p[:,1]*np.roll(p[:,0],-1))) if len(p)>=3 else 0.
def convex_hull(p):
 # Own monotonic chain, remove collinear points.
 q=sorted(set(tuple(map(float,x)) for x in p))
 def hrt(a,b,c):return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
 lower=[];upper=[]
 for x in q:
  while len(lower)>=2 and hrt(lower[-2],lower[-1],x)<=0:lower.pop()
  lower.append(x)
 for x in q[::-1]:
  while len(upper)>=2 and hrt(upper[-2],upper[-1],x)<=0:upper.pop()
  upper.append(x)
 return np.asarray(lower[:-1]+upper[:-1])
def clip(p,n,c):
 if len(p)==0:return p
 out=[]
 for a,b in zip(p,np.roll(p,-1,axis=0)):
  fa=float(a@n-c);fb=float(b@n-c);ina=fa<=1e-13;inb=fb<=1e-13
  if ina:out.append(a)
  if ina!=inb:out.append(a+(b-a)*(fa/(fa-fb)))
 return np.asarray(out).reshape((-1,2))
def inter(p,q):
 w=p.copy()
 for a,b in zip(q,np.roll(q,-1,axis=0)):
  n=np.array([b[1]-a[1],a[0]-b[0]])
  w=clip(w,n,float(n@a))
  if len(w)<3:return 0.
 return area(w)
def corner_chamfer(p):
 q=[]
 for i,v in enumerate(p):
  a=p[(i-1)%len(p)]-v;b=p[(i+1)%len(p)]-v
  da=np.linalg.norm(a);db=np.linalg.norm(b)
  if min(da,db)<1e-5:continue
  rr=float(rng.uniform(.002,.006))
  q.extend((v+a*(min(rr,.26*da)/da),v+b*(min(rr,.26*db)/db)))
 q=np.asarray(q);assert len(q)>=3 and area(q)>0
 return q
def baseplane(p):return .027+.038*p[:,0]-.024*p[:,1]
# A rock fracture facet material with no large random color islands.
def stone_mat(name,col):
 m=bpy.data.materials.new(name);m.use_nodes=True;n=m.node_tree.nodes;l=m.node_tree.links;bs=n.get('Principled BSDF')
 bs.inputs['Metallic'].default_value=0;bs.inputs['IOR'].default_value=1.46;bs.inputs['Roughness'].default_value=.88
 geo=n.new('ShaderNodeNewGeometry')
 tex=n.new('ShaderNodeTexNoise');tex.inputs['Scale'].default_value=135;tex.inputs['Detail'].default_value=2;tex.inputs['Roughness'].default_value=.7;l.new(geo.outputs['Position'],tex.inputs['Vector'])
 rgb=n.new('ShaderNodeValToRGB');rgb.color_ramp.elements[0].position=.12;rgb.color_ramp.elements[0].color=(*np.clip(np.asarray(col)*.85,0,1),1)
 rgb.color_ramp.elements[1].position=.88;rgb.color_ramp.elements[1].color=(*np.clip(np.asarray(col)*1.11,0,1),1)
 l.new(tex.outputs['Fac'],rgb.inputs['Fac']);l.new(rgb.outputs['Color'],bs.inputs['Base Color'])
 bump=n.new('ShaderNodeBump');bump.inputs['Strength'].default_value=.37;bump.inputs['Distance'].default_value=.0012;l.new(tex.outputs['Fac'],bump.inputs['Height']);l.new(bump.outputs['Normal'],bs.inputs['Normal'])
 return m
palette=[(.36,.302,.234),(.48,.422,.328),(.30,.25,.19),(.44,.385,.29)]
mats=[stone_mat('Muted different bed '+str(i),col) for i,col in enumerate(palette)]
shape=np.array([(-.39,-.23),(-.19,-.31),(.12,-.35),(.34,-.22),(.43,.02),(.31,.265),(.08,.35),(-.225,.31),(-.42,.12)])
seeds=[np.array([[-.24,-.12],[.09,-.19],[.27,.12],[-.13,.19]]),
       np.array([[-.22,-.12],[.20,.02],[-.12,.19]]),
       np.array([[-.27,-.11],[.01,-.19],[.23,-.08],[.14,.19],[-.10,.13]]),
       np.array([[-.18,-.11],[.20,-.09],[.02,.17]])]
thick=[.075,.145,.065,.105];cumul=np.r_[0.,np.cumsum(thick)]
pops=[];supports=[];totalV=0;totalF=0;total_volume=0.;records=[]
def closed_obj(name,rings,zrings,mat):
 global totalV,totalF,total_volume
 n=len(rings[0]);V=np.vstack([np.column_stack((r,z)) for r,z in zip(rings,zrings)]).astype(np.float32)
 F=[]
 # Exact closed ring side surfaces; flat fractured facets, narrow chamfers.
 for k in range(len(rings)-1):
  for i in range(n):j=(i+1)%n;F.append((k*n+i,k*n+j,(k+1)*n+j,(k+1)*n+i))
 F.append(tuple(range(n-1,-1,-1)));F.append(tuple(range((len(rings)-1)*n,len(rings)*n)))
 # Check closed oriented polyhedron edges (ngons allowed).
 d={}
 for f in F:
  for a,b in zip(f,f[1:]+f[:1]):
   k=(min(a,b),max(a,b));d.setdefault(k,[]).append((a,b))
 assert all(len(v)==2 and v[0]==v[1][::-1] for v in d.values()) and len(V)-len(d)+len(F)==2
 volume=0.
 for f in F:
  for j in range(1,len(f)-1):
   a,b,c=V[list((f[0],f[j],f[j+1]))].astype(float)
   assert np.linalg.norm(np.cross(b-a,c-a))>1e-8
   volume+=float(a@np.cross(b,c))/6
 assert volume>0.
 me=bpy.data.meshes.new(name);me.from_pydata(V.tolist(),[],F);me.update()
 ob=bpy.data.objects.new(name,me);s.collection.objects.link(ob);me.materials.append(mat)
 for f in me.polygons:f.use_smooth=False
 totalV+=len(V);totalF+=len(F);total_volume+=volume
 records.append({'name':name,'vertices':len(V),'faces':len(F),'volume_m3':volume,'closed':True})
 return ob
prev_top=None
for k in range(4):
 sc=[1.,.985,.9,.87][k];offset=np.array([[0,0],[.012,-.009],[-.024,.008],[.025,.018]])[k]
 pp=convex_hull(shape*(sc+rng.uniform(-.035,.035,len(shape))[:,None])+offset)
 w=rng.uniform(-.005,.005,len(seeds[k]));pnew=[];top_polys=[]
 for i,site in enumerate(seeds[k]):
  poly=pp.copy()
  for j,site2 in enumerate(seeds[k]):
   if j==i:continue
   poly=clip(poly,2*(site2-site),float(site2@site2-site@site+w[i]-w[j]))
  assert len(poly)>=3 and area(poly)>.004
  cen=np.mean(poly,axis=0);poly=cen+.989*(poly-cen) # actual narrow fracture gap
  poly=corner_chamfer(poly);cen=np.mean(poly,axis=0)
  # Unequal irregular ring offsets, all inside the same convex fracture cell.
  # Narrow base/top chamfers leave true supporting plane area.
  d=poly-cen
  low=cen+d*.970
  lower=cen+d*.997
  mid=cen+d
  upper=cen+d*rng.uniform(.91,.992,(len(poly),1))
  top=cen+(upper-cen)*.969
  rings=[low,lower,mid,upper,top]
  z0=baseplane(low)+cumul[k] if k else np.zeros(len(poly))
  zr=[z0]
  for f,p in zip([.055,.44,.925],rings[1:4]):zr.append(baseplane(p)+cumul[k]+f*thick[k])
  zt=baseplane(top)+cumul[k+1]
  if k==3:
   # Actual broken upper fragments: different planar truncations.
   delta=float(rng.uniform(.008,.038))
   sl=rng.uniform(-.065,.065,2)
   zt-=np.clip(delta+(top-cen)@sl,.004,.048)
   # Upper band moves to the actual fractured cap below its nominal plane.
   zr[-1]=np.minimum(zr[-1],baseplane(upper)+cumul[k+1]-np.clip(delta+(upper-cen)@sl,.004,.048)-.004)
  zr.append(zt)
  assert all(np.isfinite(q).all() for q in zr)
  if prev_top is not None:
   # Actual lower top ring is radial with respect to its original
   # cell center; do not clip against a potentially concave ring as convex.
   # Partition into strictly positive triangles from that same center.
   total=0.
   for pt,center in prev_top:
    tris=[np.asarray([center,a,b]) for a,b in zip(pt,np.roll(pt,-1,axis=0))]
    ar=np.array([area(tri) for tri in tris])
    assert np.all(ar>0) and abs(float(ar.sum())-area(pt))<1e-10
    total+=sum(inter(low,tri) for tri in tris)
   supported=total/area(low)
   supports.append(float(supported));assert supported>.45,(k,i,supported)
  closed_obj('Actual irregular bed %d fragment %d'%(k,i),rings,zr,mats[k])
  pnew.append(poly);top_polys.append((top,cen.copy()))
 # The construction stays within disjoint convex cells. Independently check
 # no positive xy cell area intersections within same bed (even before rings).
 for i in range(len(pnew)):
  for j in range(i):assert inter(pnew[i],pnew[j])<1e-10
 prev_top=top_polys;pops.append(len(pnew))
# Five chipped loose angular stone fragments on actual plane beyond the base.
for idx,(x,y,rx,ry,h) in enumerate([(-.32,-.405,.037,.025,.032),(-.18,-.412,.022,.016,.020),(.08,-.414,.048,.028,.028),(.25,-.406,.032,.021,.030),(.45,-.27,.026,.018,.022)]):
 count=5+idx%3;theta=np.linspace(0,2*np.pi,count,endpoint=False)+rng.uniform(-.17,.17,count)
 p=convex_hull(np.column_stack((x+rx*np.cos(theta)*rng.uniform(.82,1.12,count),y+ry*np.sin(theta)*rng.uniform(.8,1.1,count))))
 p=corner_chamfer(p);c=p.mean(axis=0);rings=[c+.77*(p-c),p,c+.71*(p-c)]
 zz=[np.zeros(len(p)),np.full(len(p),h*.42),h*(.85+.13*(rings[-1][:,0]-x)/rx)]
 closed_obj('Grounded chipped clast '+str(idx),rings,zz,mats[idx%4])
# Fixed daylight/neutral stage. No copied reference/terrain textures.
bpy.ops.mesh.primitive_plane_add(size=100,location=(0,0,-.0003));gr=bpy.context.object
gm=bpy.data.materials.new('Neutral ground');gm.use_nodes=True;bs=gm.node_tree.nodes.get('Principled BSDF');bs.inputs['Base Color'].default_value=(.13,.13,.13,1);bs.inputs['Roughness'].default_value=.94;gr.data.materials.append(gm)
camera=bpy.data.cameras.new('Fractured outcrop close view');cam=bpy.data.objects.new('Fractured outcrop close view',camera);s.collection.objects.link(cam);eye=Vector((.94,-1.42,.77));target=Vector((0,-.02,.17));cam.location=eye;cam.rotation_euler=(target-eye).to_track_quat('-Z','Y').to_euler();camera.type='PERSP';camera.lens=49.;camera.sensor_fit='HORIZONTAL';camera.sensor_width=36.;s.camera=cam
s.world=bpy.data.worlds.new('Natural daylight');s.world.use_nodes=True;n=s.world.node_tree.nodes;n.clear();sky=n.new('ShaderNodeTexSky');sky.sky_type='NISHITA';sky.sun_disc=True;sky.sun_size=math.radians(.53);sky.sun_intensity=1.;sky.altitude=550.;sky.air_density=1.;sky.dust_density=.55;sky.ozone_density=1.;sky.sun_elevation=math.radians(55);sky.sun_rotation=math.radians(90);bg=n.new('ShaderNodeBackground');bg.inputs['Strength'].default_value=1.;wo=n.new('ShaderNodeOutputWorld');s.world.node_tree.links.new(sky.outputs['Color'],bg.inputs['Color']);s.world.node_tree.links.new(bg.outputs['Background'],wo.inputs['Surface'])
s.render.engine='CYCLES';s.cycles.device='CPU';s.cycles.samples=32;s.cycles.use_adaptive_sampling=False;s.cycles.use_denoising=False;s.cycles.seed=20261225;s.render.threads_mode='FIXED';s.render.threads=2;s.render.resolution_x=320;s.render.resolution_y=240;s.render.resolution_percentage=100;s.render.image_settings.file_format='PNG';s.render.image_settings.color_mode='RGB';s.render.film_transparent=False;s.view_settings.view_transform='AgX';s.view_settings.look='None';s.view_settings.exposure=-3.8;s.render.filepath=str(D/'prototype.png')
receipt={'scope':'one independent angular fractured rock coupon, no measured terrain change','authored_dimensions_m':[.85,.7],'bed_thickness_m':thick,'bed_fragment_counts':pops,'grounded_clasts':5,'all_closed_oriented':True,'planar_support_ratios':supports,'min_support_ratio':min(supports),'geometry_disjoint_cells':True,'no_photograph_copied':True,'vertices':totalV,'faces':totalF,'volumes_m3':total_volume,'pieces':records,'samples':32,'CPU_threads':2,'size':[320,240],'camera':list(eye),'target':list(target)}
with (D/'receipt.json').open('x') as f:json.dump(receipt,f,indent=2)
bpy.ops.render.render(write_still=True)
receipt.update(elapsed_s=time.monotonic()-t0,png_sha=hashlib.sha256((D/'prototype.png').read_bytes()).hexdigest())
with (D/'result.json').open('x') as f:json.dump(receipt,f,indent=2)
