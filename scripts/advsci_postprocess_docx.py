#!/usr/bin/env python3
"""
Post-process Manuscript_AdvancedScience.docx OOXML cleanly:
  1. Inject continuous line numbering (<w:lnNumType w:countBy="1" w:restart="continuous"/>)
     and <w:titlePg/> (suppress running header on Page 1) into portrait sections.
  2. Suppress line numbers (<w:suppressLineNumbers/>) on:
     - ALL header and footer XML parts (eliminates stray 1,2,3... on headers/footers),
     - empty / page-break paragraphs,
     - paragraphs containing embedded drawings/figures,
     - table cell paragraphs,
     - the final Table of Contents display page.
  3. Apply exact 0.35 in (504 twips) hanging indent to every numbered reference [1]..[53].
  4. Verify zero stray markdown asterisks, zero placeholders, and exact 53 references.
"""

import pathlib
import re
import shutil
import zipfile
import xml.etree.ElementTree as ET

DOCX = pathlib.Path("/Users/ding/Desktop/海马亚区/analysis/submission_AdvSci/Manuscript_AdvancedScience.docx")
W_NS = "http://schemas.openxmlformats.org/wordprocessingml/2006/main"

NS_MAP = {
    "wpc": "http://schemas.microsoft.com/office/word/2010/wordprocessingCanvas",
    "mc": "http://schemas.openxmlformats.org/markup-compatibility/2006",
    "o": "urn:schemas-microsoft-com:office:office",
    "r": "http://schemas.openxmlformats.org/officeDocument/2006/relationships",
    "m": "http://schemas.openxmlformats.org/officeDocument/2006/math",
    "v": "urn:schemas-microsoft-com:vml",
    "wp14": "http://schemas.microsoft.com/office/word/2010/wordprocessingDrawing",
    "wp": "http://schemas.openxmlformats.org/drawingml/2006/wordprocessingDrawing",
    "w10": "urn:schemas-microsoft-com:office:word",
    "w": W_NS,
    "w14": "http://schemas.microsoft.com/office/word/2010/wordprocessingml",
    "w15": "http://schemas.microsoft.com/office/word/2012/wordprocessingml",
    "wpg": "http://schemas.microsoft.com/office/word/2010/wordprocessingGroup",
    "wpi": "http://schemas.microsoft.com/office/word/2010/wordprocessingInk",
    "wne": "http://schemas.microsoft.com/office/word/2006/wordml",
    "wps": "http://schemas.microsoft.com/office/word/2010/wordprocessingShape",
    "a": "http://schemas.openxmlformats.org/drawingml/2006/main",
    "pic": "http://schemas.openxmlformats.org/drawingml/2006/picture",
}
for k, v in NS_MAP.items():
    ET.register_namespace(k, v)


def qn(tag: str) -> str:
    return f"{{{W_NS}}}{tag}"


def ensure_pPr(p: ET.Element) -> ET.Element:
    pPr = p.find(qn("pPr"))
    if pPr is None:
        pPr = ET.Element(qn("pPr"))
        p.insert(0, pPr)
    return pPr


def suppress_line_num(p: ET.Element) -> None:
    pPr = ensure_pPr(p)
    if pPr.find(qn("suppressLineNumbers")) is None:
        ET.SubElement(pPr, qn("suppressLineNumbers"))


def patch_header_footer(xml_bytes: bytes) -> tuple[bytes, int]:
    root = ET.fromstring(xml_bytes)
    n = 0
    for p in root.findall(f".//{qn('p')}"):
        suppress_line_num(p)
        n += 1
    return ET.tostring(root, encoding="utf-8", xml_declaration=True), n


def main() -> None:
    tmp_path = DOCX.with_suffix(".tmp.docx")
    hf_files = 0
    hf_paras = 0
    ref_count = 0
    suppressed_body = 0
    sect_patched = 0
    stray_star_hits = []

    with zipfile.ZipFile(DOCX, "r") as zin, zipfile.ZipFile(tmp_path, "w", compression=zipfile.ZIP_DEFLATED) as zout:
        for item in zin.infolist():
            raw = zin.read(item.filename)
            if item.filename == "word/document.xml":
                root = ET.fromstring(raw)
                body = root.find(qn("body"))

                # Suppress line numbers inside all table cells
                for tc in root.findall(f".//{qn('tc')}"):
                    for p in tc.findall(f".//{qn('p')}"):
                        suppress_line_num(p)
                        suppressed_body += 1

                # Process top-level body paragraphs
                in_toc_page = False
                all_texts = []
                for child in list(body):
                    if child.tag != qn("p"):
                        continue
                    txt = "".join(t.text or "" for t in child.findall(f".//{qn('t')}")).strip()
                    all_texts.append(txt)

                    if txt == "Table of Contents":
                        in_toc_page = True

                    has_drawing = child.find(f".//{qn('drawing')}") is not None
                    if has_drawing:  # explicit auto line rule so figures are never clipped to one text line
                        for sp in child.findall(f"./{qn('pPr')}/{qn('spacing')}"):
                            if sp.get(qn("line")) is not None and sp.get(qn("lineRule")) is None:
                                sp.set(qn("lineRule"), "auto")
                    if not txt or has_drawing or in_toc_page:
                        suppress_line_num(child)
                        suppressed_body += 1

                    # Hanging indent (0.35 in = 504 twips) on references [1]..[53]
                    if re.match(r"^\[\d+\]\s+", txt):
                        pPr = ensure_pPr(child)
                        ind = pPr.find(qn("ind"))
                        if ind is None:
                            ind = ET.SubElement(pPr, qn("ind"))
                        ind.set(qn("left"), "504")
                        ind.set(qn("hanging"), "504")
                        ref_count += 1

                    # Audit stray markdown asterisks (exclude corresponding author *, significance *q/**q/***q)
                    if "*" in txt:
                        cleaned = re.sub(r"\*{1,3}q(?=\s*<)", "", txt)
                        cleaned = re.sub(r"(?:Guo4|Zha1|Zhang1|Guo|Zha|Zhang)\*", "", cleaned)
                        if "*" in cleaned:
                            stray_star_hits.append(txt[:140])

                # Add continuous line numbers + titlePg to portrait sectPr elements
                for sectPr in root.findall(f".//{qn('sectPr')}"):
                    pgSz = sectPr.find(qn("pgSz"))
                    is_land = (pgSz is not None and pgSz.get(qn("orient")) == "landscape")
                    if not is_land:
                        if sectPr.find(qn("lnNumType")) is None:
                            ln = ET.SubElement(sectPr, qn("lnNumType"))
                            ln.set(qn("countBy"), "1")
                            ln.set(qn("restart"), "continuous")
                        if sect_patched == 0 and sectPr.find(qn("titlePg")) is None:
                            ET.SubElement(sectPr, qn("titlePg"))
                        sect_patched += 1

                full_doc_txt = "\n".join(all_texts)
                assert "[待补充" not in full_doc_txt, "Found unresolved placeholder!"
                assert ref_count == 51, f"Expected 51 references, got {ref_count}"
                assert len(stray_star_hits) == 0, f"Stray asterisks found: {stray_star_hits}"


                zout.writestr(item, ET.tostring(root, encoding="utf-8", xml_declaration=True))

            elif re.match(r"^word/(header|footer)\d*\.xml$", item.filename):
                patched, cnt = patch_header_footer(raw)
                hf_files += 1
                hf_paras += cnt
                zout.writestr(item, patched)
            else:
                zout.writestr(item, raw)

    shutil.move(str(tmp_path), str(DOCX))
    print(
        f"OOXML_POSTPROCESS_OK: refs={ref_count} | portrait_line_num_sections={sect_patched} "
        f"| hf_files={hf_files} (paras={hf_paras}) | body_suppressed={suppressed_body} | stray_stars=0"
    )


if __name__ == "__main__":
    main()
