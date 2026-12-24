"""Create a small, entirely synthetic H5OINA-style fixture for demonstration."""
import argparse
from pathlib import Path
import numpy as np

def arrays():
    # 20 rows x 100 columns: 4 indexed blocks, 1 unindexed block.
    # First three surface normals match a*, b*, c*; fourth is >30 deg
    # from all three; last is unindexed.
    beta=np.deg2rad(103.38)
    e=np.zeros((20,100,3),dtype=float)
    e[:,0:20]=[0,np.pi/2,np.pi/2]
    e[:,20:40]=[0,np.pi/2,0]
    e[:,40:60]=[0,beta-np.pi/2,np.pi/2]
    e[:,60:80]=[0,np.arccos(1/np.sqrt(3)),np.pi/4]
    phase=np.ones((20,100),dtype=np.uint8);phase[:,80:]=0
    y,x=np.indices(phase.shape)
    return e.reshape(-1,3),x.ravel(),y.ravel(),phase.ravel()

def make(path):
    import h5py
    e,x,y,phase=arrays()
    with h5py.File(path,"x") as f:
        d=f.create_group("1/EBSD/Data")
        d["Euler"]=e;d["Euler"].attrs["Unit"]="rad"
        d["X"]=x;d["Y"]=y;d["Phase"]=phase
        h=f.create_group("1/EBSD/Header")
        h["X Cells"]=[100];h["Y Cells"]=[20]
        p=h.create_group("Phases/1")
        p["Phase Name"]=[b"Synthetic monoclinic"]
        p["Lattice Dimensions"]=[[6.790,7.020,6.467]]
        p["Lattice Angles"]=np.deg2rad([[90,103.38,90]])

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("output",nargs="?",default="synthetic.h5oina")
    a=p.parse_args();make(Path(a.output));print("Saved",a.output)
