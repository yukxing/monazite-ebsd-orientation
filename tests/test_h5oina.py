"""Optional round-trip test; no research data needed."""
import importlib.util
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from ebsd_orientation import read_h5oina, screening_outputs
from examples.make_synthetic import make

@unittest.skipUnless(importlib.util.find_spec("h5py"),"h5py unavailable")
class IOTest(unittest.TestCase):
    def test_roundtrip(self):
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/"synthetic.h5oina"
            make(path)
            data=read_h5oina(path)
            a=SimpleNamespace(input=str(path),group="1/EBSD",phase=1,unit="radians",
                frame="a_star_b_c",direction="lab2crystal",normal=(0,0,1),
                lattice=None,planes=None,threshold=30)
            out=Path(tmp)/"out";out.mkdir()
            report=screening_outputs(a,data,out)
            self.assertEqual(report["selected_pixels"],[400,400,400])
            self.assertEqual(report["valid_pixels"],1600)
            self.assertEqual(report["overlap_pixels"],0)
            self.assertTrue((out/"overview.png").exists())

if __name__=="__main__":
    unittest.main()
