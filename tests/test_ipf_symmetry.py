"""Unique-b symmetry regression tests; Orix integration is optional."""
import importlib.util
import unittest
import numpy as np
from ebsd_orientation import DEFAULT_LATTICE, FRAMES, direct, normals, DEFAULT_PLANES, unit
from ipf_symmetry import (SIGNS, reduce_directions, monazite_symmetry,
                          direction_key, direction_colours, check_colour_symmetry)
from ipf_colour_key import project


class IPFGeometry(unittest.TestCase):
    def test_unique_b_reduction(self):
        for frame in FRAMES:
            a,b,c = unit(direct(DEFAULT_LATTICE,frame).T)
            n = normals(DEFAULT_LATTICE,frame,DEFAULT_PLANES)
            probes = np.vstack([a,b,c,n,[.4,.3,-.8],[.6,.8,0],[-1,0,0]])
            equivalents = probes[:,None,:]*SIGNS[None,:,:]
            reduced = reduce_directions(equivalents)
            np.testing.assert_allclose(reduced,np.broadcast_to(reduced[:,:1],reduced.shape),atol=1e-12)
            self.assertTrue((reduced[...,1:] >= 0).all())
            np.testing.assert_allclose(
                abs(equivalents @ n.T)/np.linalg.norm(equivalents,axis=-1,keepdims=True),
                abs(reduced @ n.T),atol=1e-12)
        a = unit(direct(DEFAULT_LATTICE,FRAMES[0]).T)[0]
        self.assertLess(project(a)[0],0)
        np.testing.assert_allclose(reduce_directions(a),-a,atol=1e-12)

    def test_boundary_tie(self):
        np.testing.assert_allclose(reduce_directions([-.6,.8,0]),[.6,.8,0])
        np.testing.assert_allclose(project([1,0,0]),project([-1,0,0]))


@unittest.skipUnless(importlib.util.find_spec("orix"),"Orix unavailable")
class IPFColour(unittest.TestCase):
    def test_orix_unique_b(self):
        from orix.vector import Vector3d
        group = monazite_symmetry()
        a = unit(direct(DEFAULT_LATTICE,FRAMES[0]).T)[0]
        np.testing.assert_allclose(
            Vector3d(a).in_fundamental_sector(group).data.reshape(3), -a, atol=1e-12)
        key = direction_key()
        errors = check_colour_symmetry(key)
        self.assertLess(errors["orix_generic_equivalence_max_rgb_error"],1e-7)
        self.assertLess(errors["canonical_equivalence_max_rgb_error"],1e-7)
        v = np.random.default_rng(42).normal(size=(100,3))
        a = direction_colours(v,key,chunk_size=100)
        b = direction_colours(v,key,chunk_size=13)
        np.testing.assert_allclose(a,b,atol=1e-7)


if __name__ == "__main__":
    unittest.main()
