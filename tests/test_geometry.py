"""Run with python -m unittest discover -s tests -v (from repository root)."""
import unittest
import numpy as np
from scipy.spatial.transform import Rotation
from ebsd_orientation import (bunge, direct, normals, angles, unit,
    DEFAULT_LATTICE, DEFAULT_PLANES, FRAMES, grid_indices, valid_euler,
    classify, to_grid)
from ipf_colour_key import projection_grid


class Geometry(unittest.TestCase):
    def setUp(self):
        self.e = np.deg2rad([[0,0,0],[20,40,70],[90,90,0],[12,123,234]])

    def test_bunge(self):
        g = bunge(self.e)
        np.testing.assert_allclose(g, Rotation.from_euler("ZXZ",self.e).as_matrix().transpose(0,2,1),atol=1e-12)
        np.testing.assert_allclose(g@g.transpose(0,2,1),np.broadcast_to(np.eye(3),g.shape),atol=1e-12)
        np.testing.assert_allclose(np.linalg.det(g),1,atol=1e-12)

    def test_lattice(self):
        beta=np.deg2rad(DEFAULT_LATTICE[-1])
        n_expected=([
            [1,0,0],[0,1,0],[-np.cos(beta),0,np.sin(beta)]],
            [[np.sin(beta),0,-np.cos(beta)],[0,1,0],[0,0,1]])
        for frame,expected in zip(FRAMES,n_expected):
            A=direct(DEFAULT_LATTICE,frame)
            np.testing.assert_allclose(A.T@np.linalg.inv(A).T,np.eye(3),atol=1e-12)
            np.testing.assert_allclose(normals(DEFAULT_LATTICE,frame,DEFAULT_PLANES),expected,atol=1e-12)
        n=normals(DEFAULT_LATTICE,FRAMES[0],DEFAULT_PLANES)
        np.testing.assert_allclose(np.rad2deg(np.arccos(abs(n[0]@n[2]))),76.62,atol=1e-10)

    def test_rotation_directions_and_sign(self):
        normal=unit([1,2,3])
        n=normals(DEFAULT_LATTICE,FRAMES[0],DEFAULT_PLANES)
        g=bunge(self.e)
        for direction,matrix in zip(("lab2crystal","crystal2lab"),(g,g.transpose(0,2,1))):
            actual=angles(self.e,n,normal,direction)
            np.testing.assert_allclose(actual,angles(self.e,n,-normal,direction),atol=1e-12)
            expected=np.rad2deg(np.arccos(np.clip(abs((matrix@normal)@n.T),0,1)))
            np.testing.assert_allclose(actual,expected,atol=1e-10)
        np.testing.assert_allclose(angles(self.e[:1],n,[0,0,1],"lab2crystal"),[[90,90,13.38]],atol=1e-10)

    def test_grid_and_validity(self):
        x=np.array([1,0,1,0]);y=np.array([1,1,0,0])
        row,col=grid_indices(x,y,(2,2))
        np.testing.assert_array_equal(to_grid(np.arange(4),dict(row=row,col=col,shape=(2,2)),-1),[[3,2],[1,0]])
        with self.assertRaises(ValueError):
            grid_indices(np.zeros(4),np.zeros(4),(2,2))
        e,valid=valid_euler(self.e,np.array([1,0,1,2]),1,"radians")
        self.assertTrue(valid[0]) # zero Euler is physically valid if indexed
        data=dict(euler=e,valid=valid,lattice=DEFAULT_LATTICE)
        a,m,_=classify(data,DEFAULT_PLANES,FRAMES[0],"lab2crystal",[0,0,1],30)
        self.assertTrue(np.isnan(a[1]).all())
        self.assertFalse(m[1].any())
        self.assertEqual(m[0].tolist(),[False,False,True])
        self.assertFalse((m.sum(axis=1)>1).any())

    def test_ipf_projection_and_symmetry(self):
        X,Y,inside,v=projection_grid(201)
        np.testing.assert_allclose(np.linalg.norm(v[inside],axis=1),1,atol=1e-12)
        np.testing.assert_allclose(v[0,100],[0,0,1],atol=1e-12)
        np.testing.assert_allclose(v[0,200],[1,0,0],atol=1e-12)
        np.testing.assert_allclose(v[200,100],[0,1,0],atol=1e-12)
        n=normals(DEFAULT_LATTICE,FRAMES[0],DEFAULT_PLANES)
        dots=abs(v[inside]@n.T)
        # These three particular plane axes are invariant as unoriented
        # axes under unique-b 2/m. General hkl need not be.
        for sign in ([-1,1,-1],[1,-1,1],[-1,-1,-1]):
            np.testing.assert_allclose(dots,abs((v[inside]*sign)@n.T),atol=1e-12)
        self.assertFalse(((dots>np.cos(np.deg2rad(30))).sum(axis=1)>1).any())


if __name__=="__main__":
    unittest.main()
