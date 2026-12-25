"""Fixed landscape research camera. Only existing checked heightfields are rendered."""
from pathlib import Path
import sys,argparse,math,time,json,hashlib
import bpy,numpy as np
from mathutils import Vector
pa=argparse.ArgumentParser();pa.add_argument('--output',type=Path,required=True)
pa.add_argument('--input',action='append',required=True,help='label=absolute_or_relative_npy')
args=pa.parse_args(sys.argv[sys.argv.index('--')+1:]);out=args.output.resolve();out.mkdir(parents=True,exist_ok=False)
entries=[]
for line in args.input:
 label,fn=line.split('=',1);assert label.isalnum() and len(label)<=15
 fn=Path(fn).resolve();h=np.load(fn,allow_pickle=False);assert h.shape==(256,256) and np.isfinite(h).all()
 entries.append((label,fn,h))
assert 1<=len(entries)<=3
side=8000.;n=256;v=np.linspace(0.,side,n);x,y=np.meshgrid(v,v)
idx=np.arange(n*n).reshape(n,n);a=idx[:-1,:-1].ravel();b=idx[:-1,1:].ravel();c=idx[1:,1:].ravel();d=idx[1:,:-1].ravel()
F=np.vstack((np.stack((a,b,c),axis=-1),np.stack((a,c,d),axis=-1))).tolist()
def lin(v):return v/12.92 if v<=.04045 else ((v+.055)/1.055)**2.4
def new_scene(h):
 bpy.ops.wm.read_factory_settings(use_empty=True);sc=bpy.context.scene
 M=bpy.data.meshes.new('Ground open surface')
 M.from_pydata(np.column_stack([x.ravel(),y.ravel(),h.ravel()]).tolist(),[],F);M.update()
 obj=bpy.data.objects.new('Synthetic terrain',M);sc.collection.objects.link(obj)
 for face in M.polygons:face.use_smooth=True
 mat=bpy.data.materials.new('Matte chalk ochre — geometry-only');mat.use_nodes=True
 bs=mat.node_tree.nodes.get('Principled BSDF');bs.inputs['Base Color'].default_value=tuple(lin(c) for c in (.68,.61,.49))+(1.,);bs.inputs['Roughness'].default_value=.9
 M.materials.append(mat)
 sunD=bpy.data.lights.new('Daylight','SUN');sunD.energy=2.5;sunD.angle=math.radians(5.)
 sun=bpy.data.objects.new('Daylight',sunD);sc.collection.objects.link(sun)
 a=math.radians(-45);el=math.radians(40);toward=Vector((math.cos(el)*math.sin(a),math.cos(el)*math.cos(a),math.sin(el)))
 sun.rotation_euler=(-toward).to_track_quat('-Z','Y').to_euler()
 world=bpy.data.worlds.new('Uniform sky');world.use_nodes=True;world.node_tree.nodes['Background'].inputs[0].default_value=(.36,.48,.62,1.);world.node_tree.nodes['Background'].inputs[1].default_value=.3;sc.world=world
 camD=bpy.data.cameras.new('Fixed landscape');cam=bpy.data.objects.new('Fixed landscape',camD);sc.collection.objects.link(cam);sc.camera=cam
 camD.lens=36;camD.sensor_width=36;camD.clip_start=1;camD.clip_end=20000
 sc.render.engine='CYCLES';sc.cycles.device='CPU';sc.cycles.samples=16;sc.cycles.use_denoising=False;sc.cycles.seed=20261225
 sc.render.threads_mode='FIXED';sc.render.threads=2;sc.render.resolution_x=640;sc.render.resolution_y=360;sc.render.resolution_percentage=100
 sc.render.image_settings.file_format='PNG';sc.view_settings.view_transform='AgX'
 return sc,cam
st=time.monotonic();records=[];failed=None
for label,fn,h in entries:
 sc,cam=new_scene(h)
 for view,z,pitch in [('low',95.23241362517157,-4),('overlook',145.23241362517157,-8)]:
  if time.monotonic()-st>100.:failed='internal total time cap';break
  cam.location=(4000.,600.,z);theta=math.radians(pitch);direct=Vector((0.,math.cos(theta),math.sin(theta)));cam.rotation_euler=direct.to_track_quat('-Z','Y').to_euler()
  dest=out/(label+'-'+view+'.png');sc.render.filepath=str(dest);t=time.monotonic();bpy.ops.render.render(write_still=True);elapsed=time.monotonic()-t
  records.append(dict(label=label,view=view,height_sha256=hashlib.sha256(fn.read_bytes()).hexdigest(),png_sha256=hashlib.sha256(dest.read_bytes()).hexdigest(),render_wall_s=elapsed))
 if failed:break
report=dict(records=records,wall_s=time.monotonic()-st,failure=failed,actual_count=len(records),width=640,height=360)
(out/'evidence.json').write_text(json.dumps(report,indent=2));print(json.dumps(report))
