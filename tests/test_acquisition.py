"""Exercise the DAC interchange adapter on artificial scans without COM or vendor data."""
import csv
import math
import struct
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from runtime import bootstrap, dump
bootstrap()
from acquisition import read_registered_raw
from audit import array_projection


class Interchange(unittest.TestCase):
    def test_registered_only_and_observed_spectra(self):
        reader = {"DACFunctionInfo": {"sha256":"d"*64}}
        def export(raw, location, *, candidate_plan, keep_profile):
            self.assertEqual({p.name for p in raw.iterdir()}, {"_FUNCTNS.INF"})
            self.assertTrue(keep_profile)
            location.mkdir()
            binary = location / "scans.bin"
            times = [i*.005 for i in range(101)]
            signal = [120*math.exp(-.5*((t-.25)/.025)**2) for t in times]
            with binary.open("wb") as stream, binary.with_suffix(".bin.csv").open("w",newline="") as stat:
                writer=csv.writer(stat)
                writer.writerow(["function","scan","continuum","overload"])
                for fn in (1,2):
                    for i,(t,y) in enumerate(zip(times,signal),1):
                        stream.write(struct.pack("<iifi4f",fn,i,t,2,*( (101.,102.) if fn==1 else (253.8,255.) ),y,y/2))
                        writer.writerow([fn,i,1,0])
            functions=[{"function":1,"type":"Scan","polarity":"+","scans":101},
                       {"function":2,"type":"Diode Array","scans":101}]
            doc={"functions":functions,"curves":[],"instrument":"Synthetic", "reader_dlls":reader}
            header=location/"channels.json"
            dump(header,doc)
            dump(location/"candidate_channels.json",{**doc,"limitations":[],
                 "curves":[{"function":1,"channel":101,"scans":list(range(1,102)),"times":times,"signal":signal}]})
            return header, binary
        with tempfile.TemporaryDirectory() as temp:
            raw=Path(temp)/"synthetic.raw"
            raw.mkdir()
            (raw/"_FUNCTNS.INF").write_bytes(b"synthetic")
            (raw/"SampleList.xml").write_bytes(b"local")
            specs=[{"function":1,"polarity":"+","masses":[101],"detector":"MS"},
                   {"function":2,"wavelengths_nm":[254],"detector":"UV"}]
            with patch("acquisition.waters_profile",return_value=reader),patch("acquisition.read_raw",side_effect=export):
                curves,meta=read_registered_raw(raw,specs,reader)
            ms,uv=curves["F1:MS:101:+"],curves["F2:UV:254"]
            self.assertEqual(ms["mass_spectra"]["51"]["mz"],[101.,102.])
            self.assertEqual(len(uv["pda_spectra"]),101)
            self.assertAlmostEqual(uv["actual_wavelength_nm"],253.8,places=4)
            summary=array_projection({"i":curves},{"injections":[{"injection_id":"i","stable_injection_id":"I"}]}, {"i":meta})
            self.assertEqual(len(summary["channels"]),2)
            self.assertEqual(summary["channels"][0]["mass_spectra"]["51"]["mz"]["dtype"],"float32")

