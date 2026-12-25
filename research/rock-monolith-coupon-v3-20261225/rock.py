import bpy,bmesh,numpy as np,math,time,json,hashlib
from pathlib import Path
from mathutils import Vector
D=Path(__file__).resolve().parent;t0=time.monotonic();assert not (D/'prototype.png').exists()
bpy.ops.wm.read_factory_settings(use_empty=True);s=bpy.context.scene;rng=np.random.default_rng(2026122529)
bm=bmesh.new();bmesh.ops.create_icosphere(bm,subdivisions=6,radius=1.);bmesh.ops.recalc_face_normals(bm,faces=list(bm.faces));bm.verts.ensure_lookup_table()
for i,v in enumerate(bm.verts):v.index=i
u=np.asarray([tuple(v.co) for v in bm.verts],float);u/=np.linalg.norm(u,axis=1)[:,None]
F=np.asarray([[v.index for v in f.verts] for f in bm.faces],np.int32);bm.free();assert F.shape[1]==3
X,Y,Z=u.T;axes=np.array([.45,.35,.25]);ray=u*axes;rl=np.linalg.norm(ray,axis=1)
r=1+.105*np.sin(3.1*X+1.3*Y+2.4*Z)+.075*np.cos(2.2*Y-4.1*Z+.9)+.049*np.sin(3.7*X-2.8*Y+3.3*Z)
planes=[
 ((.31,-.19,.93),.73),((-.66,-.63,.36),.74),((.17,-.97,.25),.72),
 ((.82,-.21,.53),.68),((.86,.49,-.13),.79),((-.94,.24,.24),.82),
 ((-.28,.91,.3),.87),((.18,.86,.48),.76),((-.58,.15,.8),.75),
 ((-.51,-.74,-.44),.84),((.3,-.65,-.70),.88)]
cuts=[r.copy()]
for n,h in planes:
 n=np.asarray(n);n/=np.linalg.norm(n);dot=u@n;q=np.where(dot>1e-8,h/np.maximum(dot,1e-8),1000.)
 cuts.append(q)
caps=np.asarray(cuts);sort=np.sort(caps,axis=0);r=sort[0];facesource=np.argmin(caps,axis=0)
p=ray*r[:,None]
# Physical bottom support plane. Small facets/recesses only on exposed surface.
floor=-.205;bottom=(p[:,2]<floor);r[bottom]=floor/np.minimum(ray[bottom,2],-1e-8)
p=ray*r[:,None]
# Short discontinuous actual fissure recesses on exposed faces. These are not
# layer stacks or continuous horizontal painted belts. Piecewise-linear
# irregular fracture locus; endpoints taper to the parent rock.
def ss(x):a=np.clip(x,0.,1.);return a*a*(3-2*a)
dent=np.zeros(len(p),float)
for xa,xb,z0,slope,w,d,ys in [
 (-.33,.06,.10,.23,.014,.021,-.03),(-.17,.31,-.015,.06,.019,.019,-.055),
 (-.31,-.08,-.10,-.22,.013,.013,-.04),(.12,.38,.085,-.33,.010,.015,-.02)]:
 x=p[:,0];y=p[:,1];z=p[:,2]
 knot=np.linspace(xa,xb,6);offset=rng.uniform(-.013,.013,6)
 center=z0+slope*(x-(xa+xb)/2)+np.interp(x,knot,offset)
 q=np.abs(z-center)/w
 taper=ss((x-xa)/.06)*ss((xb-x)/.06)*ss((ys-y)/.07)*ss((z-floor)/.04)
 dent=np.maximum(dent,d*taper*np.maximum(0,1-q)**1.1)
# Local angular chips at irregular existing plane junctions. Trapezoid/diamond
# support in tangent coordinates creates actual broken facets, never a
# whole-surface periodic wave. Bound radial depression and preserve bottom.
eligible=np.flatnonzero((sort[1]-sort[0]<.09)&(facesource>0)&(u[:,1]<.12)&(p[:,2]>floor+.065))
chosen=rng.choice(eligible,size=min(34,len(eligible)),replace=False)
for j in chosen:
 c=u[j];a=np.cross(c,np.array([0,0,1.]))
 if np.linalg.norm(a)<1e-6:a=np.cross(c,np.array([0,1.,0]))
 a/=np.linalg.norm(a);b=np.cross(c,a)
 ph=float(rng.uniform(-math.pi,math.pi));aa=a*math.cos(ph)+b*math.sin(ph);bb=b*math.cos(ph)-a*math.sin(ph)
 w=float(rng.uniform(.095,.23));v=float(rng.uniform(.065,.17));ta=(u@aa)/w;tb=(u@bb)/v
 q=np.maximum.reduce((np.abs(ta),np.abs(tb),np.abs(.63*ta+.71*tb)/.97))
 h=float(rng.uniform(.005,.019));zeta=h*np.maximum(0.,1.-q)*ss((u@c-.90)/.05)*ss((p[:,2]-floor)/.065)
 dent=np.maximum(dent,zeta)
# Fine physical relief: limited to submillimetre shallow angular fluctuations.
grit=rng.uniform(-.0009,.0009,len(r))*ss((p[:,2]-floor)/.04)
r-=dent/rl;r+=grit/rl;assert np.all(r>.40)
p=ray*r[:,None];bottom=p[:,2]<floor;p[bottom]=ray[bottom]*(floor/np.minimum(ray[bottom,2],-1e-8))[:,None]
# Closed positive radial shape. Base ico cones are disjoint; positive radii
# preserved along each direction, and all triangles oriented outward.
a,b,c=p[F[:,0]],p[F[:,1]],p[F[:,2]];cross=np.cross(b-a,c-a);assert np.isfinite(cross).all() and np.all(np.einsum('ij,ij->i',cross,a)>1e-9)
st=F.ravel().astype(np.uint64);en=F[:,[1,2,0]].ravel().astype(np.uint64);key=(np.minimum(st,en)<<np.uint64(32))|np.maximum(st,en);o=np.argsort(key);ks=key[o];ix=np.r_[0,np.flatnonzero(ks[1:]!=ks[:-1])+1];cnt=np.diff(np.r_[ix,len(ks)])
assert np.all(cnt==2);l=o[ix];r0=o[ix+1];assert np.all(st[l]==en[r0]) and np.all(en[l]==st[r0]) and len(p)-len(ix)+len(F)==2
contact=(np.abs(p[F,2]-floor)<1e-7).all(axis=1);contact_area=float(np.linalg.norm(cross[contact],axis=1).sum()/2);assert contact_area>.003
volume=float(np.einsum('ij,ij->i',a,np.cross(b,c)).sum()/6);assert volume>0
p[:,2]-=floor;p32=p.astype(np.float32);me=bpy.data.meshes.new('Coherent fracture facets of one parent rock');me.from_pydata(p32.tolist(),[],F.tolist());me.update()
ob=bpy.data.objects.new('Single closed weathered parent rock',me);s.collection.objects.link(ob)
# Flat fracture facets of fine actual geometry, no sculpted normal map copying.
for f in me.polygons:f.use_smooth=False
mat=bpy.data.materials.new('Muted weathered chalk/marl parent rock');mat.use_nodes=True;n=mat.node_tree.nodes;l=mat.node_tree.links;bs=n.get('Principled BSDF');bs.inputs['Metallic'].default_value=0;bs.inputs['IOR'].default_value=1.46;bs.inputs['Roughness'].default_value=.91
g=n.new('ShaderNodeNewGeometry');tex=n.new('ShaderNodeTexNoise');tex.inputs['Scale'].default_value=112;tex.inputs['Detail'].default_value=2.;tex.inputs['Roughness'].default_value=.68;l.new(g.outputs['Position'],tex.inputs['Vector'])
ramp=n.new('ShaderNodeValToRGB');ramp.color_ramp.elements[0].position=.12;ramp.color_ramp.elements[0].color=(.298,.255,.199,1);ramp.color_ramp.elements[1].position=.88;ramp.color_ramp.elements[1].color=(.402,.351,.275,1);l.new(tex.outputs['Fac'],ramp.inputs['Fac']);l.new(ramp.outputs['Color'],bs.inputs['Base Color'])
bump=n.new('ShaderNodeBump');bump.inputs['Strength'].default_value=.38;bump.inputs['Distance'].default_value=.001;l.new(tex.outputs['Fac'],bump.inputs['Height']);l.new(bump.outputs['Normal'],bs.inputs['Normal']);me.materials.append(mat)
bpy.ops.mesh.primitive_plane_add(size=100,location=(0,0,-.0002));gr=bpy.context.object;gm=bpy.data.materials.new('Neutral ground');gm.use_nodes=True;bs=gm.node_tree.nodes.get('Principled BSDF');bs.inputs['Base Color'].default_value=(.13,.13,.13,1);bs.inputs['Roughness'].default_value=.94;gr.data.materials.append(gm)
camera=bpy.data.cameras.new('Single parent rock');cam=bpy.data.objects.new('Single parent rock',camera);s.collection.objects.link(cam);eye=Vector((.94,-1.42,.77));target=Vector((0,0,.17));cam.location=eye;cam.rotation_euler=(target-eye).to_track_quat('-Z','Y').to_euler();camera.type='PERSP';camera.lens=49.;camera.sensor_fit='HORIZONTAL';camera.sensor_width=36.;s.camera=cam
s.world=bpy.data.worlds.new('Natural daylight');s.world.use_nodes=True;n=s.world.node_tree.nodes;n.clear();sky=n.new('ShaderNodeTexSky');sky.sky_type='NISHITA';sky.sun_disc=True;sky.sun_size=math.radians(.53);sky.sun_intensity=1.;sky.altitude=550.;sky.air_density=1.;sky.dust_density=.55;sky.ozone_density=1.;sky.sun_elevation=math.radians(55);sky.sun_rotation=math.radians(90);bg=n.new('ShaderNodeBackground');bg.inputs['Strength'].default_value=1.;wo=n.new('ShaderNodeOutputWorld');s.world.node_tree.links.new(sky.outputs['Color'],bg.inputs['Color']);s.world.node_tree.links.new(bg.outputs['Background'],wo.inputs['Surface'])
s.render.engine='CYCLES';s.cycles.device='CPU';s.cycles.samples=32;s.cycles.use_adaptive_sampling=False;s.cycles.use_denoising=False;s.cycles.seed=20261225;s.render.threads_mode='FIXED';s.render.threads=2;s.render.resolution_x=320;s.render.resolution_y=240;s.render.resolution_percentage=100;s.render.image_settings.file_format='PNG';s.render.image_settings.color_mode='RGB';s.render.film_transparent=False;s.view_settings.view_transform='AgX';s.view_settings.look='None';s.view_settings.exposure=-3.8;s.render.filepath=str(D/'prototype.png')
receipt={'scope':'single coherent fractured parent rock, authored radial mesh, no measured site change','vertices':len(p),'faces':len(F),'closed_edges':len(ix),'single_closed_oriented_genus0':True,'positive_radial_values':True,'contact_area_m2':contact_area,'volume_m3':volume,'bbox_m':(p.max(axis=0)-p.min(axis=0)).tolist(),'actual_planes':len(planes),'local_chip_count':len(chosen),'maximum_depression_m':float(dent.max()),'geometry_hash':hashlib.sha256(p32.tobytes()+F.tobytes()).hexdigest(),'samples':32,'CPU_threads':2,'size':[320,240],'no_reference_image_copied':True}
with(D/'receipt.json').open('x') as f:json.dump(receipt,f,indent=2)
bpy.ops.render.render(write_still=True);receipt.update(elapsed_s=time.monotonic()-t0,png_sha=hashlib.sha256((D/'prototype.png').read_bytes()).hexdigest())
with(D/'result.json').open('x') as f:json.dump(receipt,f,indent=2)
