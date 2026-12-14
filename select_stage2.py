"""Local path probes only. Not part of the trusted verifier."""
import sys
import numpy as np
import replay

sys.path.insert(0,str(replay.SOURCE/'src'))
import bnb2 as solver
from chart_excl import Charts

files = replay.RUNS
transfer = solver.FTrans(files/'f_w030.npy',3,2,mu=[-1.1684855e-12,-1.1684853e-12])
roots = {(mode,tag):region for mode,tag,region,_ in replay.jobs()}


def probe(mode,tag,points):
    region = roots[mode,tag]
    boxes,paths = [],[]
    for point in points:
        box = np.array([region['lo'],region['hi']]).T.copy()
        path = ''
        assert np.all(box[:,0]<=point) and np.all(point<=box[:,1])
        for depth in range(136):
            boxes.append(box.copy())
            paths.append(path)
            axis = np.argmax(box[:,1]-box[:,0])
            mid = box[axis].mean()
            side = int(point[axis]>=mid)
            path += str(side)
            box[axis,1-side] = mid
    boxes = np.array(boxes)
    main = mode=='main'
    solver.OBT = None if main else solver.ObtTable4(files/'D5_nodes.npy',files/'D5_bins.json')
    infeasible,gaps = solver.infeasible(boxes)
    chart = Charts(files/'charts_w030c.json',files/'dl_ref.json').inside(boxes) if main else np.zeros(len(boxes),bool)
    target = np.full(len(boxes),replay.TARGET) if main else solver.up(replay.TARGET+solver.up(solver.obtuse_extra(boxes)))
    first = solver.lb_first(transfer,boxes)
    second,center,full = solver.lb_second(transfer,boxes)
    dual = solver.lb_dual(transfer,boxes,gaps,center,full)
    slab = solver.lb_dual2(transfer,boxes,center,full)
    for start in range(0,len(boxes),136):
        for index in range(start,start+136):
            choices = [('inf',infeasible[index]),('chart',chart[index])]
            choices += [(name,float(values[index]-target[index])) for name,values in zip(['first','second','dual','slab'],[first,second,dual,slab])]
            done = [entry for entry in choices[:2] if entry[1]]+[entry for entry in choices[2:] if entry[1]>=0]
            if done:
                print(mode,tag,len(paths[index]),done[0],float(target[index]),paths[index])
                break


near = np.array([1.9149801085827802,.8896160033521984,1.6007220522123425,.7941123162104687,.34531336569764105,.34531336569764105])
probe('main','39h',[near*[factor,factor,factor,1,1,1] for factor in [1,1.00005,1.0001,1.0003,1.001,1.005,1.02]])
probe('main','39h',[near+np.eye(6)[axis]*amount for axis,amount in [(1,2.8e-5),(4,1.1e-5),(3,4.7e-5)]])
probe('obt','17',[[3.28,1.62,height,.345,.58,.105] for height in [1.01,1.06,1.12,1.15,1.19,1.24,1.31,1.45]])
