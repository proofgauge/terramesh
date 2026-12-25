#!/usr/bin/env python3
"""Blender camera-only deterministic setup/readback. No render called here."""
import bpy,sys,math,json,hashlib
from pathlib import Path
import numpy as np
from mathutils import Matrix
def require(v,m):
 if not bool(v):raise RuntimeError(m)
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def matrix(a):return np.asarray(a,dtype=float).tolist()
def config_scene(s):
 s.render.resolution_x=320;s.render.resolution_y=180;s.render.resolution_percentage=100
 s.render.pixel_aspect_x=1.;s.render.pixel_aspect_y=1.;s.render.use_border=False;s.render.use_crop_to_border=False
 s.render.use_multiview=False
def make_camera(s,intent):
 name=intent['name'];cd=bpy.data.cameras.new(name);cam=bpy.data.objects.new(name,cd);s.collection.objects.link(cam)
 B=np.asarray(intent['B'],dtype=float);C=np.column_stack((B[0],B[1],-B[2]))
 require(np.linalg.det(C)>.999999 and np.max(np.abs(C.T@C-np.eye(3)))<1e-8,'intent rigid')
 cam.location=tuple(intent['eye']);cam.rotation_mode='QUATERNION';cam.rotation_quaternion=Matrix(C.tolist()).to_quaternion()
 cd.type='PERSP';cd.sensor_fit='HORIZONTAL';cd.sensor_width=36.;cd.sensor_height=24.;cd.lens_unit='FOV';cd.angle=math.radians(intent['hFOV_deg']);cd.shift_x=cd.shift_y=0.
 cd.clip_start=1.;cd.clip_end=100000.;cd.dof.use_dof=False
 s.camera=cam;bpy.context.view_layer.update()
 return cam
def read_camera(s,cam):
 s.camera=cam;bpy.context.view_layer.update();deps=bpy.context.evaluated_depsgraph_get();ob=cam.evaluated_get(deps);cd=cam.data
 m=ob.matrix_world.copy();normal=m.normalized();inv=normal.inverted();p=cam.calc_matrix_camera(deps,x=320,y=180,scale_x=1.,scale_y=1.)
 frames=cd.view_frame(scene=s)
 return dict(name=cam.name,eye=list(m.translation),matrix_world=matrix(m),matrix_world_normalized=matrix(normal),matrix_world_normalized_inverse=matrix(inv),
 projection=matrix(p),view_frame=[list(v) for v in frames],lens=float(cd.lens),angle=float(cd.angle),angle_x=float(cd.angle_x),angle_y=float(cd.angle_y),sensor_width=float(cd.sensor_width),sensor_height=float(cd.sensor_height),
 sensor_fit=cd.sensor_fit,clip_start=float(cd.clip_start),clip_end=float(cd.clip_end),shift=[float(cd.shift_x),float(cd.shift_y)],location=list(cam.location),rotation_quaternion=list(cam.rotation_quaternion),scale=list(cam.scale),dof=bool(cd.dof.use_dof),type=cd.type,
 resolution=[s.render.resolution_x,s.render.resolution_y,s.render.resolution_percentage],pixel_aspect=[float(s.render.pixel_aspect_x),float(s.render.pixel_aspect_y)],border=bool(s.render.use_border),multiview=bool(s.render.use_multiview))
def main():
 arg=sys.argv[sys.argv.index('--')+1:];require(len(arg)==2,'input intent/output')
 src,out=map(Path,arg);require(not out.exists(),'fresh camera receipt')
 d=json.loads(src.read_text());require(bpy.app.version==(4,3,2),'fixed Blender version')
 bpy.ops.wm.read_factory_settings(use_empty=True);s=bpy.context.scene;config_scene(s);rows=[]
 for intent in d['cameras']:
  c=make_camera(s,intent);rows.append(read_camera(s,c))
 require(len(bpy.data.objects)==2 and all(x.type=='CAMERA' for x in bpy.data.objects),'camera-only actual state')
 with out.open('x') as f:json.dump(dict(blender_version=bpy.app.version_string,intent_sha=sha(src),source_sha=sha(Path(__file__)),camera_only=True,cameras=rows),f,indent=2,allow_nan=False)
if __name__=='__main__':main()
