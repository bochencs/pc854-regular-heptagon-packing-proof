import csv
import hashlib
import math
import struct
import sys
import random
import gzip
from collections import Counter
from itertools import product
from pathlib import Path
import verify_stage2 as audit
from verify_stage2 import arb, pi7, cosine, grid, nodes, replay

jobs = list(replay.jobs())


def generate():
    audit.provenance()
    data = bytearray()

    def put(*values):
        data.extend(struct.pack('<'+'d'*len(values), *values))

    def interval(value):
        value = arb(value)
        if value == 0:
            put(0, 0)
            return
        low = math.nextafter(float(value.lower()), -math.inf)
        high = math.nextafter(float(value.upper()), math.inf)
        assert low < value < high
        put(low, high)

    density = 2*(-111+492*cosine-356*cosine**2)/97
    area = 7*(2*pi7).sin()/(4*density)
    assert area < arb(replay.TARGET)
    assert arb(2.548) < 2*arb(2).sqrt()*cosine < arb(grid['rb'][0])
    for value in (pi7, cosine, audit.apex_x, audit.apex_y, 1/(2-cosine)):
        interval(value)
    put(replay.TARGET)
    for index in range(64):
        for value in (index*arb.pi()/32).sin_cos():
            interval(value)
    for degree in range(2, 11):
        interval(arb((-1)**(degree//2))/math.factorial(degree))
    assert 2*arb(.051)**11/math.factorial(11) < arb(1e-21)
    combined = {}
    for (left,right), weights in audit.terms.items():
        sign = -1 if left < 0 else 1
        key = (sign*left,sign*right)
        old = combined.get(key,[arb(0)]*4)
        combined[key] = [val+sign*weight for val,weight in zip(old,weights)]
    active = [(key,weights) for key,weights in combined.items() if any(val != 0 for val in weights)]
    assert len(active)==10
    for (left,right),weights in active:
        put(left,right)
        for value in weights:
            interval(value)
    put(*grid['rb'],*grid['cb'],*nodes.flat)
    for contact in audit.contacts:
        put(*contact)
    charts = [row for row in audit.json.loads((audit.runs/'charts_w030c.json').read_text()) if row['ok']]
    assert len(charts)==1530
    for row in sorted(charts,key=lambda row: row['s_c']):
        put(row['s_c'],row['eta'],*row['zc'],*sum(row['Jlo'],[]))
    for mode,tag,region,stats in jobs:
        data.extend(f'{mode}_k{tag}'.encode().ljust(16,b'\0'))
        for pair in zip(region['lo'],region['hi']):
            put(*pair)
    print(hashlib.sha256(data).hexdigest())
    return data


def probes():
    prefix = '000001001011100111110001100000000011111010000100010011100111110111'
    paths = [prefix+suffix for suffix in ('00011111111100100000110001010',
             '0001111111110011000011000101','00011111111100100000111','00111111011100100000')]
    paths += ['000001001011100111110001100000000011111010000100010111100011110011110',
              '000001001011100111110001100000000011111010000100010111110011100',
              '0000010010111001111100011000011001','011011000000010100010100']
    for index,path in enumerate(paths):
        mode,tag=('main','39h') if index<7 else ('obt','17')
        region, = [reg for kind,num,reg,_ in jobs if (kind,num)==(mode,tag)]
        low,high = region['lo'].copy(),region['hi'].copy()
        for digit in path:
            axis=max(range(6),key=lambda pos:high[pos]-low[pos])
            (high if digit=='0' else low)[axis]=(high[axis]+low[axis])/2
        yield int(index<7),[float(val) for pair in zip(low,high) for val in pair]


def trials():
    rng=random.Random(854)
    for index in range(100100):
        center=rng.uniform(-16,16)
        if index%3==0:
            center=rng.randint(-128,128)*math.pi/32
        radius=rng.choice([0.,math.ulp(center),rng.random()*2,2.**rng.randrange(-60,0)])
        low,high=sorted([rng.uniform(.01,40),rng.uniform(.01,40)])
        if index%7==0:
            low=high=2.**rng.randrange(-80,80)
        if index%23==0:
            center=rng.choice([-1.,1.])*2.**rng.randrange(-1074,-990)
            radius=0.
        yield center-radius,center+radius,low,high


def prepare():
    with open('trials.bin','wb') as stream:
        for case in trials():
            stream.write(struct.pack('<4d',*case))
    with open('tight.txt','w') as stream:
        for mode,box in probes():
            print(mode,*map(float.hex,box),file=stream)


def primitives():
    with gzip.open('primitives.gz','rb') as stream:
        for case in trials():
            results=struct.unpack('<16d',stream.read(128))
            audit.ctx.prec=1280 if abs(case[0])<1e-100 else 192
            low,high,start,end=map(arb,case)
            squares=[low*low,high*high]+([arb(0)] if low<=0<=high else [])
            sines,cosines=map(list,zip(low.sin_cos(),high.sin_cos()))
            for index in range(math.ceil(case[0]*2/math.pi)-1,math.floor(case[1]*2/math.pi)+2):
                extremum=index*arb.pi()/2
                if low<=extremum<=high:
                    (sines if index%2 else cosines).append(arb((-1)**(index//2)))
            expected=[[low+start,high+end],[low-end,high-start],
                      [left*right for left,right in product((low,high),(start,end))],squares,
                      [1/end,1/start],[start.sqrt(),end.sqrt()],sines,cosines]
            for pos,values in enumerate(expected):
                left,right=map(arb,results[2*pos:2*pos+2])
                assert all(left<=val<=right for val in values),(case,pos,left,values,right)
        assert not stream.read(1)
    audit.ctx.prec=160
    print('100100 primitive cases passed')


def table(radius,angle,upper):
    if radius<arb(grid['rb'][0]) or angle>0:
        return arb(0)
    best=arb(0 if upper else 1)
    if not upper and not radius>=arb(grid['rb'][0]):
        return arb(0)
    for row,(start,end) in enumerate(zip(radii,radii[1:])):
        if radius<start or radius>end:
            continue
        for col,(bottom,top) in enumerate(zip(angles,angles[1:])):
            if angle<bottom or angle>top:
                continue
            for dist in (max(start,radius.lower()),min(end,radius.upper())):
                along=(dist-start)/(end-start)
                for alpha in (max(bottom,angle.lower()),min(top,angle.upper())):
                    across=(alpha-bottom)/(top-bottom)
                    val=sum(arb(float(nodes[row+dr,col+dc]))*fac*weight
                            for dr,fac in enumerate((1-along,along))
                            for dc,weight in enumerate((1-across,across)))
                    best=max(best,val.upper()) if upper else min(best,val.lower())
    return arb(0) if best==1 else best


radii,angles=([arb(val) for val in grid[key]] for key in ('rb','cb'))
records=sorted([record for record in audit.json.loads((audit.runs/'charts_w030c.json').read_text())
                if record['ok']],key=lambda record:record['s_c'])


def check_local(box,index):
    assert 0<=index<len(records)
    record=records[index]
    dist,horiz,height,first,middle,last=box
    sn,cs=(-middle-4*pi7).sin_cos()
    point=[cs*(horiz-dist)-sn*height-audit.base,sn*(horiz-dist)+cs*height,last-middle,
           -cs*dist-audit.apex_x,-sn*dist-audit.apex_y,first-middle-pi7]
    for pos in (2,5):
        point[pos]-=2*pi7*round(float(point[pos]/(2*pi7)))
    delta=audit.column([val-center for val,center in zip(point,record['zc'])])
    eta=arb(record['eta'])
    return (audit.norm(audit.arb_mat(record['Jlo'])*delta)<eta and
            all(gap<eta for gap in audit.geometry(point)[1].entries()))


def gap_jet(points,midpoints,half,witness):
    owner,other,side,vertex,kind,weight=witness
    assert weight>0 and kind in (0,1)
    for first,last in [(owner,other)] if kind else [(owner,other),(other,owner)]:
        dx,dy,delta=audit.difference(points,first,last)
        for edge in range(7):
            if first==owner and edge==side:
                continue
            sn,cs=(points[first][2]+(2*edge+1)*pi7).sin_cos()
            shift=cs*dx+sn*dy-cosine
            if not any(shift+(delta+(2*corner-2*edge-1)*pi7).cos()<0
                       for corner in ([vertex] if kind else range(7))):
                return None
    dx,dy,delta=audit.difference(midpoints,owner,other)
    sn,cs=(midpoints[owner][2]+(2*side+1)*pi7).sin_cos()
    sp,cp=(delta+(2*vertex-2*side-1)*pi7).sin_cos()
    value=cs*dx+sn*dy+cp-cosine
    grad=[arb(0)]*9
    grad[3*owner:3*owner+3]=[-cs,-sn,cs*dy-sn*dx+sp]
    grad[3*other:3*other+3]=[cs,sn,-sp]
    dx,dy,delta=audit.difference(points,owner,other)
    sn,cs=(points[owner][2]+(2*side+1)*pi7).sin_cos()
    spin=half[owner+3]
    hx=sum(half[body-1] for body in (owner,other) if body)
    hy=half[2] if 2 in (owner,other) else arb(0)
    cost=spin*(hx*sn.abs_upper()+hy*cs.abs_upper())
    cost+=(max(arb(0),-(cs*dx+sn*dy).lower())*spin**2+(spin+half[other+3])**2)/2
    return value,[grad[pos] for pos in (3,6,7,2,5,8)],cost


def transfer(box,lengths,half,natural):
    points=audit.canonical(box)
    value=box[0]*box[2]/2 if natural else half[0]*half[2]/2
    for first,radius in enumerate(lengths):
        last=(first+1)%3
        dx,dy,_=audit.difference(points,first,last)
        direction=[arb(0),arb.pi()/2+((box[0]-box[1])/box[2]).atan(),
                   -arb.pi()/2-(box[1]/box[2]).atan()][first]
        arg=(radius-2-cosine)/(2-cosine)
        poly=[1,arg,2*arg**2-1,arg*(4*arg**2-3)]
        slope=[0,1,4*arg,12*arg**2-3]
        accel=[0,0,4,24*arg]
        matrix=[[arb(0)]*4 for row in range(4)]
        for (left,right),weights in audit.terms.items():
            phase=left*points[first][2]+right*points[last][2]-(left+right)*direction
            sn,cs=phase.sin_cos()
            scale=audit.dot(weights,poly)
            if natural:
                value+=scale*sn
                continue
            deriv=audit.dot(weights,slope)/(2-cosine)
            freq=[0,left,right,-left-right]
            matrix[0][0]+=audit.dot(weights,accel)*sn/(2-cosine)**2
            for row in range(1,4):
                matrix[0][row]+=deriv*cs*freq[row]
                for col in range(row,4):
                    matrix[row][col]-=scale*sn*(freq[row]*freq[col])
            matrix[3][3]+=deriv*sn*radius
            matrix[0][3]-=scale*cs*freq[3]/radius
        if not natural:
            hx=[half[0],half[0]+half[1],half[1]][first]
            hy=half[2] if first else arb(0)
            radial=(dx.abs_upper()*hx+dy.abs_upper()*hy)/radius.lower()
            spin=(dx.abs_upper()*hy+dy.abs_upper()*hx)/radius.lower()**2
            widths=[radial,half[first+3],half[last+3],spin]
            for row in range(4):
                for col in range(row,4):
                    entry=matrix[row][col]
                    bound=max(arb(0),-entry.lower())/2 if row==col else entry.abs_upper()
                    value+=bound*widths[row]*widths[col]
    return value


def certify_sample(box,mode,rule,index,witnesses):
    if rule==5:
        return mode and check_local(box,index)
    dist,horiz,height=box[:3]
    left2=horiz**2+height**2
    right2=(dist-horiz)**2+height**2
    apex=height**2-horiz*(dist-horiz)
    points=audit.canonical(box)
    if rule==0:
        return (2*horiz>dist or left2<4*cosine**2 or right2<4*cosine**2 or left2>dist**2 or
                right2>dist**2 or (mode and apex<0) or left2*right2>16*height**2 or audit.overlaps(points))
    left,right=left2.sqrt(),right2.sqrt()
    if not left>0 or not right>0:
        return False
    target=arb(replay.TARGET)
    if not mode:
        top=apex/(left*right)
        def charge(radius,angle):
            return table(radius,arb(0).union(-max(arb(0),angle.upper())),True)
        target+=charge(left,(dist-horiz)/right)+charge(right,horiz/left)
        target+=-table(dist,top,False) if top<0 else charge(dist,top)
    half=[coord.rad() for coord in box]
    if rule==1:
        if transfer(box,[dist,right,left],half,True)>target:
            return True
        center=audit.canonical([coord.mid() for coord in box])
        value=audit.functional(center,audit.triples(audit.origin),audit.terms,True)[0]
        grad=audit.functional(points,audit.triples(audit.origin),audit.terms,True)[1]
        return value-audit.dot(half,list(map(abs,grad)))>target
    assert rule in (2,3,4)
    midpoints=audit.canonical([coord.mid() for coord in box])
    value,grad,_=audit.functional(midpoints,audit.triples(audit.origin),audit.terms,True)
    for witness in witnesses:
        gap=gap_jet(points,midpoints,half,witness)
        if gap is None:
            return False
        weight=witness[-1]
        value-=weight*(gap[0]+gap[2])
        grad=[val-weight*entry for val,entry in zip(grad,gap[1])]
    return value-audit.dot(half,list(map(abs,grad)))-transfer(box,[dist,right,left],half,False)>target


def recheck(bounds,details,depth=0):
    box=[(low+high)/2+arb(0,(high-low)/2) for low,high in bounds]
    if certify_sample(box,*details):
        return 1
    assert depth<15,(bounds,details)
    axis=max(range(6),key=lambda pos:box[pos].rad())
    low,high=bounds[axis]
    mid=(low+high)/2
    return sum(recheck(bounds[:axis]+[pair]+bounds[axis+1:],details,depth+1)
               for pair in ((low,mid),(mid,high)))


def parse(line):
    parts=line.split()
    mode,rule,index=map(int,parts[:3])
    coords=list(map(float.fromhex,parts[3:15]))
    assert len(coords)==12 and (len(parts)-15)%6==0
    witnesses=[(*map(int,parts[pos:pos+5]),arb(float.fromhex(parts[pos+5])))
               for pos in range(15,len(parts),6)]
    assert bool(witnesses)==(rule in (3,4))
    assert all(item[4]==0 for item in witnesses) or rule==4
    return coords,(mode,rule,index,witnesses)


def samples():
    def check(coords,details):
        bounds=list(zip(map(arb,coords[::2]),map(arb,coords[1::2])))
        assert all(low<high for low,high in bounds)
        return recheck(bounds,details)
    def subtree(stream,mode):
        coords,details=parse(next(stream))
        assert mode==details[0] and details[1]<=6
        if details[1]==6:
            left,lowcount=subtree(stream,mode)
            right,highcount=subtree(stream,mode)
            changes=[pos for pos in range(12) if left[pos]!=coords[pos]]
            assert len(changes)==1 and changes[0]%2==1
            pos=changes[0]-1
            assert coords[pos]<left[pos+1]<coords[pos+1]
            assert right==coords[:pos]+[left[pos+1]]+coords[pos+1:]
            return coords,lowcount+highcount
        check(coords,details)
        return coords,1
    with open('boxes.txt') as stream:
        for mode,expected in probes():
            coords,count=subtree(stream,mode)
            assert expected==coords
            print('tight subtree leaves',count)
        assert not stream.read()
    audit.probes()
    counts=Counter()
    total=0
    with gzip.open('samples.gz','rt') as stream:
        for number,line in enumerate(stream,1):
            coords,details=parse(line)
            counts[details[1]]+=1
            total+=check(coords,details)
            if number%5000==0:
                print(number,total,flush=True)
    assert counts==Counter({rule:10001 for rule in range(6)})
    print('Arb verified',counts,'terminal subboxes',total)


def results():
    with open('results_99_cpp.csv') as stream:
        rows=list(csv.DictReader(stream))
    assert len(rows)==99
    for row,(mode,tag,region,stats) in zip(rows,jobs):
        assert row['root']==mode+'_k'+tag and float(row['seconds'])>0
        counts={key:int(val) for key,val in row.items() if key not in ('root','seconds')}
        assert min(counts.values())>=0 and not counts['open'] and not counts['stuck']
        assert counts['nodes']==2*counts['split']+1==sum(counts.values())-counts['nodes']
        assert mode=='main' or counts['chart']==0
    for prefix in ['main','obt']:
        print(prefix,{key:sum(int(row[key]) for row in rows if row['root'].startswith(prefix))
                      for key in rows[0] if key not in ('root','seconds')})


if __name__ == '__main__':
    data = generate()
    if '--generate' in sys.argv:
        Path('inputs.bin').write_bytes(data)
    else:
        assert data == Path('inputs.bin').read_bytes()
    if '--prepare' in sys.argv:
        prepare()
    if '--primitives' in sys.argv:
        primitives()
    if '--results' in sys.argv:
        results()
    if '--samples' in sys.argv:
        samples()
