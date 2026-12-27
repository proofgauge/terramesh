"""Count every leaf on the exported nodes, including copies of a shared spray."""
from garden import *
from build import unpack
from shots import render
import ast,csv,importlib
from scipy.spatial import cKDTree

def save(n,header,rows):
    with open(n+'.csv','w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(header.split())
        w.writerows(rows)

def distance_to_caps(body,triangles,anchors):
    # Triangle-plane projection inside the closing disc of each terminal.
    tri=body[triangles].astype(float)
    q=cKDTree(tri.mean(1)).query(anchors,k=48)[1]
    a,b,c=tri[q].transpose(2,0,1,3)
    n=np.cross(b-a,c-a)
    n/=np.maximum(1.e-24,np.linalg.norm(n,axis=2,keepdims=True))
    point=anchors[:,None,:]
    def dot(u,v):return np.sum(u*v,axis=-1)
    inside=np.ones(q.shape,bool)
    for p,r in [(a,b),(b,c),(c,a)]:
        inside&=dot(np.cross(r-p,point-p),n)>=-1e-10
    return np.where(inside,np.abs(dot(point-a,n)),np.inf).min(axis=1)

def attachments():
    d,arr=decode()
    models,placed=unpack()
    meshes=d['meshes']
    refs=d['nodes']
    roots=[refs[k] for k in d['scenes'][0]['nodes']]
    assert len(roots)==14
    metrics=[];details=[]
    done={}
    def material(p):return d['materials'][p['material']]['name']
    for ix,node in enumerate(roots[:12]):
        model,x,y,z,yaw=placed[ix]
        age,height,far,parts,nodes=models[model]
        children=node['children']
        assert len(children)==len(nodes)
        bark=meshes[refs[children[0]]['mesh']]['primitives'][0]
        anchors=world(np.array([refs[j]['translation'] for j in children[1:]]))
        gaps=distance_to_caps(world(arr(bark['attributes']['POSITION'])),arr(bark['indices']).reshape(-1,3),anchors)
        assert gaps.max()<.00001,(ix,gaps.max())
        count=miss=outside=0;worst=0
        for child,ref in zip(children[1:],nodes[1:]):
            q=refs[child]
            mesh=q['mesh']
            if mesh not in done:
                v,f,joins=parts[ref[0]]
                faces={material(p):p for p in meshes[mesh]['primitives']}
                leaves=faces['Upper'];wood=faces['Wood']
                assert leaves['attributes']['POSITION']==wood['attributes']['POSITION']
                pos=world(arr(leaves['attributes']['POSITION']))
                assert np.array_equal(pos,v[:,:3])
                leaf_faces=arr(leaves['indices']).reshape(-1,3)
                wood_faces=arr(wood['indices']).reshape(-1,3)
                assert np.array_equal(leaf_faces[:,::-1],arr(faces['Silver']['indices']).reshape(-1,3))
                assert len(leaf_faces)==len(joins)*(2 if far else 12)
                assert np.array_equal(leaf_faces[::2 if far else 12,0],joins[:,0])
                wood_set=np.unique(wood_faces)
                outside=int(np.count_nonzero(~np.isin(joins[:,1],wood_set)))
                assert outside==0
                a,b=joins.T
                errors=np.linalg.norm(pos[a]-pos[b],axis=-1)
                assert not np.any(v[a,9]) and not np.any(v[b,9])
                # Identical starting positions, flex values and transforms imply equality under wind.
                assert np.array_equal(pos[a],pos[b])
                done[mesh]=(len(joins),errors.max(),outside)
                details.append([mesh,model,ref[0],len(joins),len(wood_faces),len(leaf_faces),float(errors.max()),outside])
            n,e,orphan=done[mesh]
            count+=n
            miss+=n if e*q['scale'][0]>.005 else 0
            outside+=orphan
            worst=max(worst,float(e)*q['scale'][0])
        dist=[math.hypot(x-X,y-Y) for j,(_,X,Y,*_) in enumerate(placed[:12])
              if abs(j%4-ix%4)+abs(j//4-ix//4)==1]
        assert min(dist)>=5 and max(dist)<=8
        assert not miss and not outside
        metrics.append([ix+1,round(x,5),round(y,5),int(age),round(height,4),'far' if far else 'near',
                        sum(len(p[0]) for p in parts),len(gaps),round(gaps.max()*1000,7),count,miss,outside,
                        worst*1000,round(min(dist),4),round(max(dist),4)])
    save('leaves','tree x_m y_m years height_m detail vertices sprays max_socket_mm blades over5mm outside max_base_mm adjacent_min_m adjacent_max_m',metrics)
    save('twigs','mesh model template blades woody_triangles green_triangles max_base_m outside',details)
    print('blades',sum(row[9] for row in metrics),'sprays',sum(row[7] for row in metrics),'max socket mm',max(row[8] for row in metrics))

def supports():
    card=json.loads(CARD.read_text())
    code=ast.parse(card['call'],mode='eval').body
    mod=importlib.import_module(Path(card['module']).stem)
    a=getattr(mod,code.func.id)(*map(ast.literal_eval,code.args))
    for k in ['size_m','views','stand','light']:assert card[k]==a[k]
    scene,data=decode()
    floor=scene['nodes'][scene['scenes'][0]['nodes'][-1]]
    p=scene['meshes'][floor['mesh']]['primitives'][0]
    xyz=world(data(p['attributes']['POSITION']))
    assert np.array_equal(xyz[:,2],np.zeros(4))
    tris=xyz[data(p['indices']).reshape(-1,3)]
    rows=[]
    for x,y,degrees in card['stand']:
        z=mod.ground(x,y)
        proxy=np.array([[0,-.112,0],[0,.112,0],[.141,-.112,0],[.141,.112,0],[0,0,.91],[0,0,1.70]])
        figure=transform(proxy,dict(translation=[x,z,-y],rotation=[0,math.sin(math.radians(degrees)/2),0,math.cos(math.radians(degrees)/2)]))
        assert abs(np.ptp(figure[:,2])-1.7)<1.e-6
        gap=[]
        for pt in figure[:4]:
            for a0,b,c in tris:
                u,v=np.linalg.solve(np.column_stack([b-a0,c-a0])[:2],(pt-a0)[:2])
                if u>=0 and v>=0 and u+v<=1:break
            else:raise AssertionError('no floor')
            gap.append(abs((a0+u*(b-a0)+v*(c-a0)-pt)[2]))
        assert max(gap)<=.01
        rows.append([x,y,1.7,max(gap)*1000])
    save('support','x y height_m max_mm',rows)
    eyes=[]
    for i,v in enumerate(card['views']):
        k='probe'
        height=20.25*math.dist(v['eye'],v['look'])/v['lens']
        VIEWS[k]=(v['eye'],v['look'],height)
        for rgb,m in render('day' if v['hour']=='day' else 'moon',k,480,1,1,864):
            assert m[135,240] in (1,2,3)
            eyes.append([i,v['hour'],int(m[135,240]),'wood' if m[135,240]==1 else 'leaf'])
    save('sight','view hour center_material target',eyes)

if __name__=='__main__':
    attachments()
    supports()
