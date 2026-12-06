"""Check rendered files, page links, font runs, numerical types and bound fingerprints."""
import json
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
for wheel in sorted((ROOT / "wheelhouse").glob("*.whl")):
    sys.path.insert(0, str(wheel))

from openpyxl import load_workbook
from report_pdf import page_plans, unresolved_candidates, verify_pdf, write_pdf
from report_text import font_profile
from report_workbook import number_format
from reporting import render_reports, render_trial


class ReportChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.dictionary = json.loads((ROOT / "assets" / "field-dictionary.json").read_text(encoding="utf-8"))

    def assert_workbook_centered(self, workbook):
        for sheet in workbook:
            for row in sheet.iter_rows():
                for cell in row:
                    if sheet is workbook.worksheets[0] and cell.row < 3 and cell.value is None:
                        continue  # The first sheet reserves space around its fingerprint banner.
                    alignment = cell.alignment
                    self.assertEqual((alignment.horizontal, alignment.vertical, alignment.wrap_text),
                                     ("center", "center", True), f"{sheet.title}!{cell.coordinate}")

    def package(self, lange):
        eid="evidence_id:"+"e"*64
        ix="injection_id:"+"a"*64
        sheet={"skill_release":{"release_id":"2.0.0"},"report_language":lange,
               "tasks":[{"task_id":"known_target","research_question":"样品 A1 的检测结果"}]}
        sample={"injection_id":ix,"target_id":"T1","evidence_id":eid,"sample_id":"试样 A1 ¹H μ →",
                "quant_result":"provisional","target_area":0.000031,"response_ratio":0.0000001,"target_rt_min":1.3245678}
        evidence={"task_id":"known_target","injection_id":ix,"evidence_id":eid,"injection_label":"样品 A1 ¹H μ →",
                  "details":["Line "+str(i) for i in range(80)],"panels":[
                      {"role":"uv_full","label":"P 与 IS","x":[0,1,2,3,4],"y":[0,2,None,5,0],"x_unit":"min","y_unit":"AU",
                       "peaks":[{"rt_min":3,"left_rt_min":2,"right_rt_min":4,"area":0.000031}]}]}
        science={"task_ids":["known_target"],"tables":{"known_target":[sample]},"evidence":[evidence],
                 "conclusions":[{"task_id":"known_target","section":"conclusions","kind":"provisional","zh":"样品 A1 暂定。","en":"Provisional in A1.","evidence_ids":[eid]}]}
        return sheet,science,eid

    def test_roundtrip_both_languages_and_short_codes(self):
        digests={"input_sha256":"1"*64,"release_sha256":"2"*64,"science_sha256":"3"*64}
        with tempfile.TemporaryDirectory() as name:
            layouts=[]
            for lang in ("en","zh"):
                sheet,science,eid=self.package(lang)
                folder=Path(name)/lang
                report=render_reports(folder,sheet,science,digests,self.dictionary)
                self.assertEqual(report["evidence_pages"][eid],[1,2,3])
                self.assertEqual(len(report["result_sha256"]),64)
                layouts.append(report["layout_sha256"])
                wb=load_workbook(folder/"results.xlsx",rich_text=True)
                self.assert_workbook_centered(wb)
                ws=wb.worksheets[0]
                cols=self.dictionary["tables"]["known_target"]["columns"]
                cell=ws.cell(4,cols.index("response_ratio")+1)
                self.assertEqual(cell.value,0.0000001)
                self.assertEqual(cell.fill.fgColor.rgb[-6:],"FFD59C")
                self.assertIn("E+",cell.number_format)
                page=ws.cell(4,cols.index("evidence_page")+1)
                self.assertEqual((page.value,page.hyperlink.target),(1,"evidence.pdf#page=1"))
                wb.close()
                with self.assertRaisesRegex(ValueError,"fingerprint"):
                    verify_pdf(folder/"evidence.pdf",report["layout"]["evidence_pages"],["0"*12]*3)
                with self.assertRaises(FileExistsError):
                    render_reports(folder,sheet,science,digests,self.dictionary)
            self.assertNotEqual(*layouts)

    def test_display_at_threshold(self):
        self.assertIn("#",number_format(self.dictionary["fields"]["fold_b_over_a"],1.996,{}))

    def test_pair_axes_and_missing_known_slots(self):
        a={"role":"positive","x":[0,1,2],"y":[0,4,90],"y_unit":"counts"}
        b={"role":"negative","x":[0.1,1.1,2.1],"y":[0,8,0],"y_unit":"counts"}
        record={"task_id":"candidate_comparison","panels":[a,b]}
        _,pos=page_plans(record,"en")[0][0]
        _,neg=page_plans(record,"en")[0][1]
        self.assertEqual(pos["x_range"],neg["x_range"])
        self.assertEqual(pos["x_range"],(0,2.1))
        self.assertEqual((pos["x"],neg["x"]),(a["x"],b["x"]))
        record={"task_id":"feature_tracking","panels":[{**a,"role":"comparison_a","x_range":[.8,1.1]},
                {**b,"role":"comparison_b","x_range":[.9,1.2]}],"details":{"status":"detected_a_only"}}
        (box1,p),(box2,q)=page_plans(record,"en")[0]
        self.assertEqual((p["x_range"],q["x_range"]),((.8,1.2),(.8,1.2)))
        self.assertEqual((p["y_range"],q["y_range"]),((4,8),(4,8)))
        self.assertEqual(box1[1],box2[1])
        know={"task_id":"known_target","panels":[]}
        empty=page_plans(know,"en")[0]
        some=page_plans({**know,"panels":[{**a,"role":"target_uv_local"}]},"en")[0]
        self.assertEqual([box for box,p in some],[box for box,p in empty])
        self.assertTrue(all(not p.get("x") and p["status"]=="not_available" for _,p in empty))

    def test_indistinguishable_structures_in_physical_pdf(self):
        from pypdf import PdfReader
        match={"peak_id":"p1","measured_mz":110.1}
        labels=["C1","C2","C3"]
        candidates=[{"candidate_id":s,"support":["MS"],"conflicts":["UV"] if s=="C3" else [],
                     "discriminator":s+" NMR test","measured_ion_matches":[{**match,"theoretical_mz":110+.01*i}]} for i,s in enumerate(labels)]
        entry={"task_id":"structure_hypothesis","injection_id":"I1","evidence_id":"ev1",
               "panels":[{"role":"structure","label":s,"smiles":"CCO"} for s in labels],"details":{"candidates":candidates}}
        self.assertEqual(unresolved_candidates(entry),[["C1","C2"]])
        with tempfile.TemporaryDirectory() as folder:
            path=Path(folder)/"example.pdf"
            plan=write_pdf(path,[entry],"2.0.0",["a"*12]*3,"zh")
            verify_pdf(path,plan,["a"*12]*3)
            pages=[p.extract_text() for p in PdfReader(str(path)).pages]
            self.assertIn("当前证据无法区分",pages[0])
            self.assertIn("C1, C2",pages[0])

    def test_trial_pages_are_distinct_and_show_actual_method(self):
        from pypdf import PdfReader
        sheet,science,_=self.package("en")
        sheet["status"]="draft"
        sheet["tasks"][0]["method"]={"rt_window_min":[0.95,1.05]}
        with tempfile.TemporaryDirectory() as folder:
            path=Path(folder)/"batch.trial.pdf"
            checked=render_trial(path,sheet,science)
            self.assertGreater(checked["physical_pages"],1)
            pdf=PdfReader(str(path))
            text=[page.extract_text() for page in pdf.pages]
            self.assertTrue(all("DRAFT" in t and "RESULT " not in t and "receipt.json" not in t for t in text))
            self.assertIn("Decision impact","".join(text))
            self.assertIn("0.95","".join(text))
            self.assertIn("Area 3.1e-05","".join(text))
            self.assertEqual(pdf.metadata["/Subject"],"uplc-ms/representative-trial-v1")
            self.assertEqual(checked,render_trial(path,sheet,science))

    def test_shared_workbook_matrix_and_structure(self):
        sheet,science,_=self.package("zh")
        digests={key:"a"*64 for key in ("input_sha256","release_sha256","science_sha256")}
        ix=science["evidence"][0]["injection_id"]
        for task in ("candidate_comparison","feature_tracking","structure_hypothesis"):
            sheet["tasks"].append({"task_id":task})
            science["task_ids"].append(task)
            eid=task+"-1"
            if task=="candidate_comparison":
                panels=[{"role":"positive","x":[1,2,3],"y":[0,4,0],"x_unit":"min","y_unit":"counts"},
                        {"role":"negative","status":"not_acquired"}]
            elif task=="feature_tracking":
                panels=[{"role":"comparison_a","x":[0,1,2],"y":[0,2,0],"y_unit":"counts","x_limits":[0.9,1.1]},
                        {"role":"comparison_b","x":[0,1,2],"y":[0,4,0],"y_unit":"counts","x_limits":[0.9,1.1]}]
            else:
                panels=[{"role":"approved_candidate","smiles":"CCO","label":"C1"}]
            science["evidence"].append({"task_id":task,"injection_id":ix,"evidence_id":eid,"panels":panels,"details":{"fold_b_over_a":2}})
            science["conclusions"].append({"task_id":task,"section":"conclusions","kind":"fixture","zh":"已记录。","en":"Recorded.","evidence_ids":[eid]})
        key={"group_id":"G1","trace":"F1","response_basis":"raw_area","response_unit":"counts min"}
        science["matrix_cells"]=[{**key,"injection_id":ix,"matrix_status":"quantified","comparable_response":1.996}]
        science["tables"].update(structural_hypotheses=[{"group_id":"G1","hypothesis_id":"H1","structure":"CCO",
                                                       "evidence_ids":["structure_hypothesis-1"]}])
        with tempfile.TemporaryDirectory() as folder:
            result=render_reports(folder,sheet,science,digests,self.dictionary)
            wb=load_workbook(Path(folder)/"results.xlsx",rich_text=True)
            self.assert_workbook_centered(wb)
            self.assertEqual(wb["检出矩阵"].cell(2,5).value,1.996)
            self.assertEqual(wb.sheetnames[-1],"字段字典")
            self.assertEqual(len(wb.sheetnames),9)
            page=result["evidence_pages"]["structure_hypothesis-1"][0]
            self.assertEqual(wb["候选结构与证据"].cell(2,8).value,page)
            wb.close()


if __name__=="__main__":
    unittest.main()
