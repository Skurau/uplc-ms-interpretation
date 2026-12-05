"""Independent directories, mixed tasks, blocked inputs and immutable correction history."""
import copy
import csv
import json
import math
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

SKILL = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(SKILL / "scripts"))
from runtime import dump, sha


class Workflow(unittest.TestCase):
    def test_all_tasks_order_and_delivery(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            release = json.loads((SKILL / "release.json").read_text(encoding="utf-8"))
            sheet = {"schema_version":"2.0.0", "batch_id":"SYNTHETIC", "revision":1, "status":"frozen",
                     "skill_release":{"release_id":release["release_id"], "sha256":release["release_sha256"]},
                     "original_request":None, "sources":[], "injections":[], "tasks":[]}
            for i, factor in enumerate((1., 2.), 1):
                name = f"inj-{i}"
                path = root / (name + ".csv")
                with path.open("w", newline="", encoding="utf-8") as stream:
                    writer = csv.writer(stream)
                    writer.writerow(["channel_id","function_id","detector","polarity","unit","rt_min",
                                     "intensity","wavelength_nm","center_mz"])
                    for step in range(301):
                        t = step/100
                        a = math.exp(-.5*((t-1)/.035)**2)
                        b = math.exp(-.5*((t-2)/.035)**2)
                        for c, f, d, p, u, y, w, m in [
                            ("uv","F3","UV","","mAU",100*a*factor+50*b,254,""),
                            ("pos","F1","MS","+","count",1000*a*factor,"",101),
                            ("neg","F2","MS","-","count",500*a*factor,"",99)]:
                            writer.writerow([c,f,d,p,u,t,y,w,m])
                sheet["sources"].append({"source_id":name,"kind":"trace_export","root_id":"data",
                                        "relative_path":path.name,"sha256":sha(path)})
                sheet["injections"].append({"injection_id":name,"sample_id":name,"source_id":name,
                                            "acquisition_id":name,"role":"target","plate_id":"P","well_id":f"A{i}",
                                            "substrate_id":"S","conditions":{"factor":i},"mapping_ref":"task_sheet#injections"})
            target = {"target_id":"product","primary_is":"IS","channel_id":"uv","is_channel_id":"uv",
                      "assignment_reference":"task_sheet#tasks","rt_window_min":[.8,1.2],
                      "is_rt_window_min":[1.8,2.2],"requested_wavelength_nm":254,
                      "method_group":"test","normalization":{"qualification_reference":"task_sheet#tasks",
                      "plate_members":{"P":["inj-1","inj-2"]}}}
            tracking = {"channels":["pos"],"rt_window_min":[.1,2.9],"rt_tolerance_min":.03,
                        "mz_tolerance":.5,"uv_similarity":.98,"raw_area_comparability_ref":"task_sheet#tasks",
                        "fold_limits":[.5,2]}
            masses = [{"channel_id":c,"theoretical_mz":m,"polarity":p,"rt_window_min":[.8,1.2],
                       "adduct":ion} for c,m,p,ion in (("pos",101.05,"positive","[M+H]+"),
                                                       ("neg",99.04,"negative","[M-H]-"))]
            for tid, method in [("known_target",{"targets":[target]}),
                                 ("candidate_comparison",{"mass_groups":[{"structures":["candidate A"],"ions":masses}]}),
                                 ("feature_tracking",tracking),("structure_hypothesis",{})]:
                sheet["tasks"].append({"task_id":tid,"scope":{"batch_id":"SYNTHETIC"},"research_question":tid,
                                       "source_ids":["inj-1","inj-2"],"method":method})
            def cli(*args, code=0):
                proc = subprocess.run([sys.executable,"-B",str(SKILL/"scripts/run.py"),*map(str,args)],
                                      capture_output=True, encoding="utf-8", errors="replace",
                                      env={**__import__("os").environ,"PYTHONUTF8":"1"})
                self.assertEqual(proc.returncode, code, msg=proc.stdout + proc.stderr)
                return json.loads(proc.stdout)
            def run(sheet, output, *extra, code=0):
                dump(root/"sheet.json",sheet)
                return cli("run","--sheet",root/"sheet.json","--root",f"data={root}","--out",root/output,*extra,code=code)
            blocked = copy.deepcopy(sheet)
            blocked["sources"][0]["sha256"] = "0"*64
            self.assertEqual(run(blocked,"A",code=2)["status"],"preflight_blocked")
            self.assertFalse((root/"A").exists())
            draft = copy.deepcopy(sheet)
            draft["status"] = "draft"
            draft["representative_injections"] = [{"scope":{"batch_id":"SYNTHETIC"},"injection_ids":["inj-1"],
                                                   "reference":"task_sheet#injections"}]
            self.assertEqual(run(draft,"A")["status"],"draft")
            self.assertTrue((root/"A.trial.pdf").is_file())
            a=run(sheet,"A")
            self.assertEqual(a["status"],"qualification_pending")
            self.assertFalse((root/"A.trial.pdf").exists())
            self.assertEqual(run(sheet,"A")["status"],"already_sealed")
            self.assertEqual({p.name for p in (root/"A").iterdir()},
                             {"results.xlsx","evidence.pdf","summary.md","reproduce"})
            records=json.loads((root/"A/reproduce/results/science-records.json").read_text(encoding="utf-8"))
            self.assertEqual(len(records["task_ids"]),4)
            q=records["tables"]["known_target"]
            for idx, row in enumerate(q, 1):
                self.assertAlmostEqual(row["response_ratio"], 2.*idx, places=6)
                self.assertAlmostEqual(row["relative_yield"], .5*idx, places=6)
                self.assertIsNone(row["yield"])
            self.assertTrue(records["tables"]["peak_observations"])
            self.assertTrue(records["tables"]["isolation_priority"])
            sheet["sources"].reverse()
            sheet["tasks"].reverse()
            sheet["injections"].reverse()
            b=run(sheet,"B")
            self.assertEqual(a["result_sha256"],b["result_sha256"])
            self.assertEqual(cli("compare",root/"A",root/"B")["comparison"],"all_stages_match")
            self.assertEqual(cli("verify",root/"B")["result_sha256"],b["result_sha256"])
            # An editorial revision reuses science while language changes its layout.
            previous=json.loads((root/"B/reproduce/results/receipt.json").read_text(encoding="utf-8"))
            revised={**sheet,"language":"en","report_revision":2,"correction":{
                "kind":"report","previous_result_sha256":b["result_sha256"],"reason":"English copy requested",
                "old_value":"zh","new_value":"en","affected":["reports"],"reference":"task_sheet#language"}}
            c=run(revised,"C","--previous",root/"B")
            self.assertNotEqual(c["result_sha256"],b["result_sha256"])
            self.assertEqual(cli("verify",root/"C")["science_sha256"],previous["science_sha256"])
            with (root/"B/summary.md").open("a",encoding="utf-8") as stream:
                stream.write("edited")
            self.assertIn("sealed file mismatch",cli("verify",root/"B",code=2)["detail"])


if __name__ == "__main__":
    unittest.main()

