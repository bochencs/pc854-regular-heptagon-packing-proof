"""Local audit: uv run --with python-flint --with numpy python -B verify_stage2.py"""
import hashlib
import ast
import json
import math
from pathlib import Path
from fractions import Fraction

import numpy as np
from flint import arb, arb_mat, arb_series, ctx
import exact
import replay

if not __debug__:
    raise RuntimeError('Assertions required')
ctx.prec = 160
home = Path(__file__).resolve().parent
release, = (home/'release').iterdir()
runs = release/'runs'
manifest = (home/'members.sha256').read_text().splitlines()
assert hashlib.sha256((home/'members.sha256').read_bytes()).hexdigest()=='c56a67e3e4e9ca8a64b17a7bd5047848a9e7a4613d0488bee696e44c7acf71ea'
assert hashlib.sha256((home/'heptagon-packing-v1.0.1.zip').read_bytes()).hexdigest()=='53c19877f8daae7e3cf4a867b8b0af23e81732055a9e5b5c4e61578e9decd45c'
assert len(manifest) == 209
for line in manifest:
    digest, name = line.split('  ', 1)
    assert hashlib.sha256((release/name).read_bytes()).hexdigest() == digest
pi7 = arb.pi()/7
cosine = pi7.cos()
base = 1+cosine
normal = 3*pi7
apex_x = (2*cosine*(5*pi7).sin()-(2*cosine+base*(5*pi7).cos())*normal.sin())/(2*pi7).sin()
apex_y = (2*cosine-apex_x*normal.cos())/normal.sin()
zero = arb(0)
origin = [zero]*6
flex = [zero,arb(1),zero,-normal.sin(),normal.cos(),zero]
contacts = exact.contacts
ref = json.loads((runs/'dl_ref.json').read_text())
assert list(map(tuple,ref['contacts'])) == contacts
for pair, value in zip(sum(ref['C0'], []), [zero,zero,base,zero,apex_x,apex_y]):
    assert arb(pair[0]-1e-15) < value < arb(pair[1]+1e-15)
coeff = list(map(lambda val: arb(float(val)), np.load(runs/'f_w030.npy')))
indices = range(6)


def dot(left, right):
    return sum(first*second for first,second in zip(left,right))


def column(values):
    return arb_mat([[val] for val in values])


def norm(matrix):
    return max(sum(abs(matrix[row,col]) for col in range(matrix.ncols())).upper()
               for row in range(matrix.nrows()))


def state(point):
    return [(zero,zero,zero),(base+point[0],point[1],point[2]),
            (apex_x+point[3],apex_y+point[4],pi7+point[5])]


def difference(points, first, second):
    return tuple(right-left for left,right in zip(points[first],points[second]))


def geometry(point, velocity=None, slabs=False):
    points = state(point)
    rows, gaps, curvature = [], [], []
    for owner,other,vertex,edge in contacts:
        dx,dy,delta = difference(points,owner,other)
        angle = points[owner][2]+(2*edge+1)*pi7
        phase = delta+(2*vertex-2*edge-1)*pi7
        sn,cs = angle.sin_cos()
        sp,cp = phase.sin_cos()
        gaps.append(cs*dx+sn*dy+cp-cosine)
        row = [zero]*9
        row[3*owner:3*owner+3] = [-cs,-sn,cs*dy-sn*dx+sp]
        row[3*other:3*other+3] = [cs,sn,-sp]
        rows.append(row[3:])
        if slabs:
            for step in range(1,7):
                shift = 2*step*pi7
                assert (angle+shift).cos()*dx+(angle+shift).sin()*dy+(phase-shift).cos()-cosine < -arb('0.14')
        if velocity is not None:
            vx,vy,omega = difference(velocity,owner,other)
            spin = velocity[owner][2]
            curvature.append(2*spin*(cs*vy-sn*vx)-spin*spin*(cs*dx+sn*dy)-cp*omega*omega)
    return arb_mat(rows+[flex]),column(gaps),curvature


def contraction(point,inverse,radius):
    points = state(point)
    rows = [arb_mat(1,6) for _ in range(3)]+[arb_mat([inverse.entries()[pos:pos+6]]) for pos in range(0,36,6)]
    estimates = []
    for owner,other,vertex,edge in contacts:
        dx,dy,delta = difference(points,owner,other)
        sn,cs = (points[owner][2]+(2*edge+1)*pi7).sin_cos()
        phase = delta+(2*vertex-2*edge-1)*pi7
        vx,vy,omega = difference([rows[:3],rows[3:6],rows[6:]],owner,other)
        spin = rows[3*owner+2]
        mixed = spin.transpose()*(vy*cs-vx*sn)
        hess = mixed+mixed.transpose()-spin.transpose()*spin*(cs*dx+sn*dy)-omega.transpose()*omega*phase.cos()
        estimates.append((radius*sum(map(abs,hess.entries()))).upper())
    return max(estimates)


def harmonics(weights):
    result = {}
    for index,weight in enumerate(weights):
        degree,rest = divmod(index,25)
        first,second = divmod(rest,5)
        if (first in (2,4)) == (second in (2,4)):
            continue
        left,right = (first+1)//2,(second+1)//2
        if first in (2,4):
            right = -right
        else:
            left = -left
        for order in (1,-1):
            freq = (7*abs(left),7*abs(right)) if order==1 else (7*left,7*right)
            for key,factor in [(freq,1),(freq[::-1],-(-1)**(left+right))]:
                values = result.setdefault(key,[zero]*4)
                values[degree] += factor*weight
    return result


def functional(points, velocity, terms, canonical=False):
    total,second = zero,zero
    grad = [zero]*9
    for first,last in [(0,1),(1,2),(2,0)]:
        dx,dy,_ = difference(points,first,last)
        vx,vy,_ = difference(velocity,first,last)
        px,py,alpha = points[first]
        qx,qy,beta = points[last]
        total += (px*qy-py*qx)/2
        grad[3*first] += qy/2
        grad[3*first+1] -= qx/2
        grad[3*last] -= py/2
        grad[3*last+1] += px/2
        second += velocity[first][0]*velocity[last][1]-velocity[first][1]*velocity[last][0]
        radius = (dx*dx+dy*dy).sqrt()
        angle = arb.atan2(dy,dx)
        radial = (dx*vx+dy*vy)/radius
        spin = (dx*vy-dy*vx)/(radius*radius)
        scale = 1/(2-cosine)
        arg = (radius-2-cosine)*scale
        poly = [1,arg,2*arg*arg-1,arg*(4*arg*arg-3)]
        deriv = [0,1,4*arg,12*arg*arg-3]
        twice = [0,0,4,24*arg]
        for (left,right),weights in terms.items():
            phase = left*(alpha-angle)+right*(beta-angle)
            sn,cs = phase.sin_cos()
            value = dot(weights,poly)
            slope = dot(weights,deriv)*scale
            accel = dot(weights,twice)*scale*scale
            speed = left*velocity[first][2]+right*velocity[last][2]-(left+right)*spin
            total += value*sn
            second += sn*(accel*radial*radial+slope*radius*spin*spin-value*speed*speed)
            second += 2*cs*radial*(slope*speed+value*(left+right)*spin/radius)
            along = slope*sn/radius
            transverse = -(left+right)*value*cs/(radius*radius)
            for body,sign,freq in [(first,-1,left),(last,1,right)]:
                grad[3*body] += sign*(dx*along-dy*transverse)
                grad[3*body+1] += sign*(dy*along+dx*transverse)
                grad[3*body+2] += freq*value*cs
    return total,([grad[pos] for pos in (3,6,7,2,5,8)] if canonical else grad[3:]),second


def triples(vector):
    return [(zero,zero,zero),vector[:3],vector[3:]]


def derivative(weights):
    return dot(functional(state(origin),triples(flex),harmonics(weights))[1],flex)


unit = [zero]*100
unit[9] = arb(1)
mu = -derivative(coeff)/(derivative(unit)-derivative([zero]*100))
print('mu',mu,flush=True)
assert arb(-1.1684855e-12) < mu < arb(-1.1684853e-12)
coeff[9] += mu
assert 4*sum(map(abs,coeff)) < arb('0.2436')
terms = harmonics(coeff)
identity = arb_mat([[int(row==col) for col in indices] for row in indices])


def certify(record, previous):
    center = column(list(map(arb,record['zc'])))
    jac,gaps,_ = geometry(center.entries())
    inverse = jac.inv()
    offset = norm(gaps)
    assert offset < arb('1e-16') and norm(inverse)<15
    rho,eta = arb(record['rho']),arb(record['eta'])
    assert rho==arb(6e-5) and arb('0.000058')<eta<rho
    exported = arb_mat(record['Jlo'])
    assert all(low<=high for low,high in zip(exported.entries(),arb_mat(record['Jhi']).entries()))
    assert norm((jac-exported)*exported.inv()) < arb('1e-13')
    assert norm(jac)<5
    width = eta+rho*arb('1e-12')
    radius = rho*arb('1.10')
    cube = (center+inverse*column([arb(0,radius)]*6)).entries()
    assert all(abs(value)<arb('0.03') for value in cube)
    full,_,_ = geometry(cube,slabs=True)
    bound = norm(full*inverse-identity)
    assert bound < arb('0.07') and width+offset < (1-bound)*radius, bound
    sharp = contraction(cube,inverse,rho*arb('1.0000000005'))
    assert width+offset+arb('1e-8') < (1-sharp)*rho,sharp
    if previous is not None:
        old,oldjac,oldwidth,oldrho = previous
        jump = oldjac*(center-old)
        assert norm(jump)+norm(oldjac*inverse)*2*offset < oldrho*arb('0.95')
        assert abs(jump[5,0]) < oldwidth*arb('0.92')
        assert abs(jump[5,0])+arb('1e-5') < oldwidth+width
    else:
        assert norm(center)==0
    def check(midpoints, widths, depth):
        box = [mid+arb(0,rad) for mid,rad in zip(midpoints,widths)]
        point = (center+inverse*column(box)).entries()
        matrix,_,_ = geometry(point)
        local = (matrix*inverse).inv()
        velocity = triples((inverse*local).entries()[5::6])
        curvature = geometry(point,velocity)[2]
        _,gradient,hessian = functional(state(point),velocity,terms)
        weights = local.transpose()*(inverse.transpose()*column(gradient))
        result = hessian-dot(weights.entries()[:5],curvature)
        if result>arb('0.001') and all(val>arb('0.00001') for val in weights.entries()[:5]):
            return
        assert depth<24,(result,weights)
        axis = [3,0,2,4,1,5][depth%6]
        smaller = widths.copy()
        smaller[axis] /= 2
        for sign in (-1,1):
            child = midpoints.copy()
            child[axis] += sign*smaller[axis]
            check(child,smaller,depth+1)
    check(origin,[radius]*6,0)
    return center,jac,width,rho


def charts():
    records = json.loads((runs/'charts_w030c.json').read_text())
    usable = [record for record in records if record['ok']]
    assert len(usable)==1530
    central = certify(usable[0],None)
    ends = [central,central]
    for index,record in enumerate(usable[1:],1):
        branch = int(record['s_c']>0)
        ends[branch] = certify(record,ends[branch])
        if index%250==0:
            print(index,flush=True)
    for branch,endpoint in enumerate(ends):
        center,_,width,_ = endpoint
        walk_end = dot(flex,center.entries())+(1 if branch else -1)*width
        assert walk_end>arb('0.05011') if branch else walk_end<arb('-0.03017')
    print('1530 charts and 1529 links verified')


def check_derivatives():
    def basis(angle):
        return [1,(7*angle).cos(),(7*angle).sin(),(14*angle).cos(),(14*angle).sin()]

    def raw(length,first,last):
        arg = (2*length-2*cosine-4)/(4-2*cosine)
        radial = [1,arg,2*arg**2-1,4*arg**3-3*arg]
        return dot(coeff,[poly*left*right for poly in radial for left in basis(first) for right in basis(last)])

    sample = [arb(val)/1000 for val in (4,8,-12,2,7,13)]
    for direction in [flex,[arb(val)/11 for val in (5,-6,7,8,-9,3)]]:
        series = [arb_series([val,speed],prec=3) for val,speed in zip(sample,direction)]
        points = state(series)
        direct = (points[1][0]*points[2][1]-points[1][1]*points[2][0])/2
        for first,last in [(0,1),(1,2),(2,0)]:
            dx,dy,_ = difference(points,first,last)
            length = (dx*dx+dy*dy).sqrt()
            angle = (dy/dx).atan()
            if dx[0]<0:
                angle += arb.pi()
            left,right = points[first][2]-angle,points[last][2]-angle
            direct += raw(length,left,right)-raw(length,right+pi7,left+pi7)
            direct += raw(length,pi7-right,pi7-left)-raw(length,-left,-right)
        value,gradient,hessian = functional(state(sample),triples(direction),terms)
        for order,expected in enumerate((value,dot(gradient,direction),hessian/2)):
            assert abs(direct[order]-expected)<arb('1e-35')
    print('Direct four-term series and harmonic jets agree')


def arithmetic():
    critical = base*apex_y/2
    assert 0<arb(1.5326754446782214)-critical<arb('2e-16')
    assert 6*pi7/(1-cosine)<arb('27.2')
    assert cosine*cosine>arb(0.8) and arb(2).sqrt()*cosine>arb(1.2)
    assert 2*arb(3).sqrt()<arb(3.5) and ((4+cosine)/cosine)**2<30
    assert arb(1.5707963267948966)<arb.pi()/2<arb(math.nextafter(1.5707963267948966,math.inf))
    assert arb(0.8975979010266552)>2*pi7
    eps = Fraction(1,2**53)
    def padded(value,sign):
        return Fraction(value+sign*(abs(value)*2**-51+2**-1000))
    factorial = 1.0
    for degree in range(26):
        factorial *= max(1,degree)
        if degree<24:
            assert padded(1/factorial,-1)<Fraction(1,math.factorial(degree))<padded(1/factorial,1)
    for degree in range(1,28,2):
        assert padded(1/degree,-1)<Fraction(1,degree)<padded(1/degree,1)
    assert Fraction(4,5)**24/math.factorial(24)<eps/1000
    assert Fraction(1,5)**28/29<eps/1000
    assert (arb.pi()/16).tan()<arb('0.2')
    twice_low = float(padded(math.nextafter(0.9009688679024191,-math.inf)*2,-1))
    assert padded(twice_low*twice_low,-1)<4*exact.low**2
    for factor in [1,2]:
        lower = float(padded(2*1.5707963267948966,-1))
        upper = float(padded(2*math.nextafter(1.5707963267948966,math.inf),1))
        assert arb(float(padded(lower*(factor/7),-1)))<factor*pi7<arb(float(padded(upper*(factor/7),1)))
    assert (1+eps)**32-1< Fraction(1,10**14)
    assert 128*eps<Fraction(1,10**12)
    print('Constants, coefficients, remainder and padding budgets verified')


def provenance():
    sources = {path.stem:ast.parse(path.read_text()) for path in (release/'src').glob('*.py')}
    assert len(sources)==52
    for name in ('rig','bnb2','chart_excl'):
        imports = set()
        for node in ast.walk(sources[name]):
            if isinstance(node,ast.ImportFrom):
                imports.add(node.module)
            elif isinstance(node,ast.Import):
                imports.update(alias.name for alias in node.names)
        assert imports & sources.keys() <= {'rig','chart_excl'}
    jobs = list(replay.jobs())
    def records(path):
        boxes = np.load(path,allow_pickle=False)
        assert boxes.shape[1:]==(6,2) and boxes.dtype==np.float64 and np.isfinite(boxes).all()
        assert np.all(boxes[:,:,0]<=boxes[:,:,1])
        return [box.tobytes() for box in boxes]
    frontier = records(runs/'sweep_main_a1r/open_38.npy')
    shards = [entry for index in range(6) for entry in records(runs/f'sweep_main_a1s/open_38s{index}.npy')]
    assert len(frontier)==19980 and sorted(frontier)==sorted(shards)
    for mode,count,total in [('main',54,94051366),('obt',45,35742831)]:
        selected = [(region,stats) for kind,tag,region,stats in jobs if kind==mode]
        assert len(selected)==count and sum(stats['processed'] for region,stats in selected)==total
        edge = -1e-12
        for region,stats in selected:
            low,high = region['lo'],region['hi']
            assert low[3]==edge and low[3]<high[3]
            edge = high[3]
            assert low[0] <= (2*cosine if mode=='main' else arb(2.548))
            assert low[1]==0 and low[2] <= (arb(2).sqrt()*cosine if mode=='main' else cosine*cosine)
            assert high[:3]==[4.,2.,3.5] and max(low[4:])<=0 and min(high[4:])>2*pi7
        assert edge>2*pi7
    print('Release hashes, sweep dependency boundary and 99 reference roots verified')


def lattice():
    assert 1<apex_x<arb('1.1') and arb('1.6')<apex_y<arb('1.7')
    assert apex_x+base>2 and 2*base-apex_x>2
    assert (apex_x**2+apex_y**2).sqrt()<2 and ((apex_x-base)**2+apex_y**2).sqrt()<2
    assert geometry(origin)[0].det().abs_lower()>arb('0.1')
    for owner,other,vertex,edge in contacts:
        angles = [0,0,1]
        rel = angles[other]+2*vertex-angles[owner]-2*edge-1
        closest = min(abs((rel+2*step)%14-7) for step in range(7))
        assert abs(rel%14-7)==closest
    print('Lattice separation and rank verified')


grid = json.loads((runs/'D5_bins.json').read_text())
nodes = np.load(runs/'D5_nodes.npy')
assert nodes.shape==(30,21) and nodes.dtype==np.float64
assert np.all((0<=nodes)&(nodes<0.23347)) and not nodes[:2].any() and not nodes[:,-1].any()
assert grid['rb'][0]==2.5483247845270696 and grid['rb'][-1]==4
assert grid['cb'][0]==-1 and grid['cb'][-1]==0
for key,size in [('rb',30),('cb',21)]:
    values = list(map(Fraction,grid[key]))
    assert len(values)==size and all(right-left>Fraction(49,1000) for left,right in zip(values,values[1:]))


def leaf(path,main):
    low = [1.8019377358048,0.,1.2,.794] if main else [2.548,0.,.8,.34]
    high = [4.,2.,3.5,.796 if main else .36]
    low += [-1e-12]*2
    high += [.8975979010266552]*2
    for digit in path:
        axis = max(indices,key=lambda pos: high[pos]-low[pos])
        (low if digit=='1' else high)[axis] = (low[axis]+high[axis])/2
    return [(arb(left)+arb(right))/2+arb(0,(arb(right)-arb(left))/2) for left,right in zip(low,high)]


def canonical(box):
    dist,horiz,height,first,middle,last = box
    return [(zero,zero,first),(dist,zero,middle),(horiz,height,last)]


def check_chart(box):
    dist,horiz,height,first,middle,last = box
    sn,cs = (-middle-4*pi7).sin_cos()
    point = [cs*(horiz-dist)-sn*height-base,sn*(horiz-dist)+cs*height,last-middle,
             -cs*dist-apex_x,-sn*dist-apex_y,first-middle-pi7]
    jac = geometry(origin)[0]
    gaps = geometry(point)[1]
    first_chart = json.loads((runs/'charts_w030c.json').read_text())[0]
    assert norm(jac*column(point))<arb(first_chart['eta']) and norm(gaps)<arb(first_chart['eta'])


def outgoing(box):
    dist,horiz,height = box[:3]
    left = (horiz**2+height**2).sqrt()
    right = ((dist-horiz)**2+height**2).sqrt()
    assert left<arb(grid['rb'][0]) and right<arb(grid['rb'][0])
    cosine_top = (height**2-horiz*(dist-horiz))/(left*right)
    assert cosine_top<0 and dist>arb(grid['rb'][0]) and dist<4
    result = arb(1)
    for row in range(29):
        start,end = map(arb,grid['rb'][row:row+2])
        if dist<start or dist>end:
            continue
        for col in range(20):
            bottom,top = map(arb,grid['cb'][col:col+2])
            if cosine_top<bottom or cosine_top>top:
                continue
            for length in (max(start,dist.lower()),min(end,dist.upper())):
                for angle in (max(bottom,cosine_top.lower()),min(top,cosine_top.upper())):
                    along,across = (length-start)/(end-start),(angle-bottom)/(top-bottom)
                    value = sum(arb(float(nodes[row+dr,col+dc]))*weight*factor
                                for dr,weight in enumerate((1-along,along))
                                for dc,factor in enumerate((1-across,across)))
                    result = min(result,value.lower())
    assert result<1
    return max(zero,result)


def overlaps(points):
    for first,last in [(0,1),(1,2),(2,0)]:
        possible = False
        for owner,other in [(first,last),(last,first)]:
            dx,dy,delta = difference(points,owner,other)
            for edge in range(7):
                sn,cs = (points[owner][2]+(2*edge+1)*pi7).sin_cos()
                shift = cs*dx+sn*dy-cosine
                if shift< -1:
                    continue
                if not any(shift+(delta+(2*vertex-2*edge-1)*pi7).cos()<0 for vertex in range(7)):
                    possible = True
        if not possible:
            return True
    return False


def slab_bound(box):
    mid = [val.mid() for val in box]
    points = canonical(box)
    value,gradient,_ = functional(canonical(mid),triples(origin),terms,True)
    slopes = functional(points,triples(origin),terms,True)[1]
    candidates = []
    for first,last,vertex,edge in contacts:
        owner,other = (first+1)%3,(last+1)%3
        def support(configuration,step):
            dx,dy,delta = difference(configuration,owner,other)
            sn,cs = (configuration[owner][2]+(2*edge+5+2*step)*pi7).sin_cos()
            sp,cp = (delta+(2*vertex-2*edge-1-2*step)*pi7).sin_cos()
            row = [zero]*9
            row[3*owner:3*owner+3] = [-cs,-sn,cs*dy-sn*dx+sp]
            row[3*other:3*other+3] = [cs,sn,-sp]
            return cs*dx+sn*dy+cp-cosine,[row[pos] for pos in (3,6,7,2,5,8)]
        assert all(support(points,step)[0]<0 for step in range(1,7))
        gap,row = support(canonical(mid),0)
        candidates.append((gap,row,support(points,0)[1]))
    candidates = [candidates[pos] for pos in (3,0,1,4,2)]
    multipliers = [zero]*5
    for sweep in range(12):
        for index,(gap,row,full) in enumerate(candidates):
            weight = max(zero,(multipliers[index]+dot(gradient,row)/dot(row,row)).mid())
            change = weight-multipliers[index]
            gradient = [val-change*entry for val,entry in zip(gradient,row)]
            multipliers[index] = weight
        lower = value
        residual = slopes.copy()
        for weight,(gap,row,full) in zip(multipliers,candidates):
            assert weight>=0
            lower -= weight*gap
            residual = [val-weight*entry for val,entry in zip(residual,full)]
        if lower-sum(abs(val)*coord.rad() for val,coord in zip(residual,box))>arb(1.5326754446782214):
            return True
    return False


def bound_leaf(box,main,depth=0):
    if overlaps(canonical(box)):
        return 1
    mids = [val.mid() for val in box]
    center = functional(canonical(mids),triples(origin),terms,True)[0]
    gradient = functional(canonical(box),triples(origin),terms,True)[1]
    lower = center-sum(abs(slope)*val.rad() for slope,val in zip(gradient,box))
    if not main:
        lower += outgoing(box)
    if lower>arb(1.5326754446782214):
        return 1
    assert depth<18,(lower,box)
    axis = max(indices,key=lambda pos:box[pos].rad())
    count = 0
    for sign in (-1,1):
        child = box.copy()
        half = child[axis].rad()/2
        child[axis] = mids[axis]+sign*half+arb(0,half)
        count += bound_leaf(child,main,depth+1)
    return count


def probes():
    prefix = '000001001011100111110001100000000011111010000100010011100111110111'
    check_chart(leaf('00000100101110011111000110000000001111101000010001001110011111011100011111111100100000110001010',True))
    assert slab_bound(leaf(prefix+'00011111111100100000111',True))
    print('Chart and slab leaves verified')
    for main,path in [(True,prefix+'0001111111110011000011000101'),
                      (True,prefix+'00111111011100100000'),(True,'000001001011100111110001100000000011111010000100010111100011110011110'),
                      (True,'000001001011100111110001100000000011111010000100010111110011100'),
                      (True,'0000010010111001111100011000011001'),(False,'011011000000010100010100')]:
        print('leaf',len(path),bound_leaf(leaf(path,main),main),flush=True)


if __name__=='__main__':
    provenance()
    lattice()
    arithmetic()
    check_derivatives()
    charts()
    probes()
