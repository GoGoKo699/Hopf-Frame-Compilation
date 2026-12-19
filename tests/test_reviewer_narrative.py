from __future__ import annotations

import json
import re
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path
from urllib.parse import unquote

from scripts.check_presentation import github_math_failures


ROOT = Path(__file__).resolve().parents[1]

PRIMARY_PAGES = (
    "README.md",
    "REVIEW.md",
    "docs/README.md",
    "docs/ZERO_CLEAN_FRAMES.md",
    "docs/HOPF_INTERFACE.md",
    "docs/COMPILER_THEOREM.md",
    "docs/FAULT_TOLERANT_COMPILER.md",
    "docs/OPERATOR_SOURCE_COMPILER.md",
    "docs/ONE_CLEAN_COMPILER.md",
    "docs/CONDITIONAL_SUFFIX_COMPILER.md",
    "docs/T_DEPTH_COMPILER.md",
    "research/depth/SOURCE_T_DEPTH.md",
    "research/depth/SHALLOW_SOURCE_OBSTRUCTION.md",
    "docs/CONDITIONAL_GEOMETRIC_SOURCE.md",
    "docs/GROUPED_PROGRAM_PREFETCH.md",
    "docs/CHUNKED_DIRTY_INDICATOR.md",
    "docs/HOPF_ERROR_ACCUMULATION.md",
    "research/depth/HOPF_FLAG_ECHO.md",
    "research/depth/HOPF_RADIAL_FILTER.md",
    "docs/PARALLEL_DIRTY_LOOKUP.md",
    "docs/DIRTY_SUM_COMPRESSION.md",
    "research/depth/BATCHED_DIRTY_LOOKUP.md",
    "docs/AMORTIZED_DIRTY_LOOKUP.md",
    "research/endpoint/ENDPOINT_TREE_TRANSPORT.md",
    "research/endpoint/WEIGHTED_TRANSPORT_BLOCK.md",
    "research/endpoint/RESIDUAL_ASSEMBLY.md",
    "docs/BORROWED_WORKSPACE_COMPILER.md",
    "docs/OPEN_PROBLEM.md",
    "docs/QBP_APPROXIMATION.md",
    "docs/QBP_CONSEQUENCE.md",
    "docs/FRAME_SAFE_COMPILATION.md",
    "docs/COMPILER_BOUNDARIES.md",
    "docs/VERIFICATION.md",
    "docs/SOURCE_MAP.md",
    "docs/RELATED_WORK.md",
    "compiler_robust_hopf/README.md",
    "tests/README.md",
    "scripts/README.md",
    "assets/README.md",
    "provenance/README.md",
    "manuscript/README.md",
    "manuscript/PUBLICATION_SCOPE.md",
    "verification/fault_tolerant/README.md",
)


TABLE_MATH_PAGES = (
    "README.md",
    "REVIEW.md",
    "docs/HOPF_INTERFACE.md",
    "docs/COMPILER_THEOREM.md",
    "docs/FAULT_TOLERANT_COMPILER.md",
    "docs/OPERATOR_SOURCE_COMPILER.md",
    "docs/ONE_CLEAN_COMPILER.md",
    "docs/CONDITIONAL_SUFFIX_COMPILER.md",
    "docs/T_DEPTH_COMPILER.md",
    "research/depth/SOURCE_T_DEPTH.md",
    "research/depth/SHALLOW_SOURCE_OBSTRUCTION.md",
    "docs/CONDITIONAL_GEOMETRIC_SOURCE.md",
    "docs/GROUPED_PROGRAM_PREFETCH.md",
    "docs/CHUNKED_DIRTY_INDICATOR.md",
    "docs/HOPF_ERROR_ACCUMULATION.md",
    "research/depth/HOPF_FLAG_ECHO.md",
    "research/depth/HOPF_RADIAL_FILTER.md",
    "docs/PARALLEL_DIRTY_LOOKUP.md",
    "docs/DIRTY_SUM_COMPRESSION.md",
    "research/depth/BATCHED_DIRTY_LOOKUP.md",
    "docs/AMORTIZED_DIRTY_LOOKUP.md",
    "research/endpoint/ENDPOINT_TREE_TRANSPORT.md",
    "research/endpoint/WEIGHTED_TRANSPORT_BLOCK.md",
    "research/endpoint/RESIDUAL_ASSEMBLY.md",
    "docs/OPEN_PROBLEM.md",
    "docs/BORROWED_WORKSPACE_COMPILER.md",
    "docs/QBP_APPROXIMATION.md",
    "docs/QBP_CONSEQUENCE.md",
    "docs/SOURCE_MAP.md",
    "manuscript/PUBLICATION_SCOPE.md",
)


def markdown_pages():
    """Inspect the full reading corpus, excluding generated/dependency trees."""
    for path in sorted(ROOT.rglob("*.md")):
        parts = path.relative_to(ROOT).parts
        if any(part.startswith(".") or part in {
            "node_modules", "__pycache__", "build", "dist"
        } for part in parts):
            continue
        yield path


DIAGRAMS = (
    "assets/state-vs-frame.svg",
    "assets/two-qubit-obstruction.svg",
    "assets/strict-zero-echo.svg",
    "assets/tree-cut-routing.svg",
    "assets/literature-lineage.svg",
)

PROCESS_PHRASES = (
    "PR #",
    "Issue #",
    "pull request",
    "merge-ref",
    "all-workspace-unified-final",
    "reviewer-narrative-redesign",
    "peer-review-revision-2026-09",
    "compiler-reader-refurnishing-2026-09",
)

MARKDOWN_LINK = re.compile(r"\[[^\]]*\]\(([^)]+)\)")
HTML_IMAGE = re.compile(r"<img\s+[^>]*src=\"([^\"]+)\"", re.IGNORECASE)
INLINE_CODE = re.compile(r"`([^`\n]+)`")
PROTECTED_INLINE_MATH = re.compile(r"\$`[^`\n]+`\$")
MATH_FUNCTION_CODE = re.compile(
    r"(?<![A-Za-z])(?:Theta|Omega|sqrt|partial|lambda|min|max|diag|O)\s*[(_]"
)
KET_CODE = re.compile(r"\|[^`]*>")
SINGLE_SYMBOL_CODE = re.compile(r"^[A-Za-z](?:_[A-Za-z0-9]+)?$")
GROUP_SYMBOL_CODE = re.compile(r"^[A-Z]{1,3}\(\d+\)$")
ARITHMETIC_CODE = re.compile(r"^[0-9A-Za-z_{}(), ]*[+*/-][0-9A-Za-z_{}(), +*/-]*$")


def local_target(page: Path, raw_target: str) -> Path | None:
    target = unquote(raw_target.strip())
    if not target or target.startswith(("http://", "https://", "mailto:", "#")):
        return None
    target = target.split("#", 1)[0].split("?", 1)[0]
    if not target:
        return None
    return (page.parent / target).resolve()


def compact(text: str) -> str:
    return " ".join(text.split())


def markdown_table_body_line(line: str) -> bool:
    stripped = line.strip()
    if not (stripped.startswith("|") and stripped.endswith("|")):
        return False
    return bool(stripped.strip("|: -"))


def code_span_looks_mathematical(span: str) -> bool:
    if any(token in span for token in ("<=", ">=", "=", "^", "**")):
        return True
    if MATH_FUNCTION_CODE.search(span) or KET_CODE.search(span):
        return True
    if "pi/" in span or SINGLE_SYMBOL_CODE.fullmatch(span):
        return True
    if GROUP_SYMBOL_CODE.fullmatch(span):
        return True
    if ARITHMETIC_CODE.fullmatch(span):
        words = re.findall(r"[A-Za-z]+", span)
        return bool(words) and all(len(word) <= 3 for word in words)
    return False


class ReviewerNarrativeTests(unittest.TestCase):
    def test_primary_pages_exist_and_have_no_workflow_language(self) -> None:
        for relative in PRIMARY_PAGES:
            path = ROOT / relative
            self.assertTrue(path.is_file(), msg=relative)
            text = path.read_text(encoding="utf-8")
            for phrase in PROCESS_PHRASES:
                self.assertNotIn(phrase, text, msg=f"{phrase!r} in {relative}")

    def test_repository_mathematics_uses_github_safe_commands(self) -> None:
        self.assertEqual(github_math_failures(ROOT), [])

    def test_markdown_tables_render_mathematics_instead_of_code(self) -> None:
        offenders: list[str] = []
        for relative in TABLE_MATH_PAGES:
            text = (ROOT / relative).read_text(encoding="utf-8")
            for line_number, line in enumerate(text.splitlines(), start=1):
                if not markdown_table_body_line(line):
                    continue
                line_without_protected_math = PROTECTED_INLINE_MATH.sub("", line)
                for span in INLINE_CODE.findall(line_without_protected_math):
                    if code_span_looks_mathematical(span):
                        offenders.append(f"{relative}:{line_number}: `{span}`")

        self.assertFalse(
            offenders,
            msg="Math-like code spans remain in Markdown tables:\n"
            + "\n".join(offenders),
        )

        readme = (ROOT / "README.md").read_text(encoding="utf-8")
        self.assertIn(r"W_{\mathbb R}|0^n\rangle=|\psi\rangle", readme)
        hopf = (ROOT / "docs" / "HOPF_INTERFACE.md").read_text(
            encoding="utf-8"
        )
        self.assertIn(
            r"$W_{\mathbb C,\mathrm{mag}}=D_{\mathrm{ph}}W_{\mathbb R}$",
            hopf,
        )
        accounting = (ROOT / "docs" / "QBP_CONSEQUENCE.md").read_text(
            encoding="utf-8"
        )
        self.assertIn(r"\|\widehat{\nabla E_O}-\nabla E_O\|_{\infty}", accounting)

    def test_paper_title_and_complete_frame_opening(self) -> None:
        title = "Sublogarithmic T-Depth for Complete Hopf Frames"
        for page in ("README.md", "REVIEW.md", "manuscript/README.md",
                     "manuscript/PUBLICATION_SCOPE.md", "llms.txt"):
            self.assertEqual((ROOT / page).read_text().splitlines()[0], "# " + title, page)
        self.assertIn(f'title: "{title}"', (ROOT / "CITATION.cff").read_text())
        readme = (ROOT / "README.md").read_text(encoding="utf-8")
        opening = compact(readme[:1500]).lower()
        self.assertLess(len(readme), 15_000)
        for term in ("every column of a prescribed hopf frame",
                     "arbitrary quantum state", "worst-case t-count",
                     "total elementary gate count", "1/64", "borrowed qubits",
                     "optimal t-depth remains open"):
            self.assertIn(term, opening)
        for term in ("State preparation fixes one column", "complete operator",
                     "coordinate-frame columns"):
            self.assertIn(term, compact(readme))
        self.assertNotIn("yuan and zhang determine", opening)

    def test_main_theorems_precede_supporting_material(self) -> None:
        scope = (ROOT / "manuscript/PUBLICATION_SCOPE.md").read_text()
        readme = (ROOT / "README.md").read_text()
        for page in (scope, readme):
            headings = re.findall(r"^### Theorem (\d+)\. (.+)$", page, re.MULTILINE)
            self.assertEqual([number for number, _ in headings], ["2", "1", "3"])
            for (_, heading), topic in zip(headings, ("Hopf frames", "state preparation", "lookup")):
                self.assertIn(topic, heading)
            self.assertIn("First-column corollary of Theorem 2", page)
            self.assertIn("ZERO_CLEAN_FRAMES.md", page)
            self.assertIn("GoGoKo699/Borrowed-Qubit-State-Preparation", page)
            self.assertLess(page.index("### Theorem 3."), page.index("## Supporting results"))
        for number in (1, 2, 3):
            self.assertIn(f'<a id="theorem-{number}">', scope)
            self.assertIn(f"manuscript/PUBLICATION_SCOPE.md#theorem-{number}", readme)
        for dependency in ("SHIFTED_KEY_ROUTING.md", "QUERY_DEPTH_FRAME_TRANSFER.md",
                           "PARALLEL_BILINEAR_WORD_QUERY.md", "CLIFFORD_COUNT_AT_SQUARE_ROOT_WIDTH.md"):
            self.assertIn(dependency, scope)
        self.assertIn(r"\|VJ_1-J_1(W\otimes I_b)\|_{\rm op}\le 1/64", scope)
        self.assertIn(r"|x,y\oplus f(x),w\rangle", scope)
        self.assertIn(r"D_T=O(d(p)+Ms/B^2)", scope)

    def test_complete_narrative_follows_the_paper_sections(self) -> None:
        review = (ROOT / "REVIEW.md").read_text(encoding="utf-8")
        guide = (ROOT / "manuscript/README.md").read_text(encoding="utf-8")
        self.assertLess(len(review), 20_000)
        headings = (
            "Introduction",
            "Computational model and main results",
            "From state preparation to Hopf frames",
            "Overview of the construction",
            "Exact coherent lookup with borrowed workspace",
            "Recursive depth reduction",
            "From coherent lookup to complete frames",
            "Simultaneously optimal gate counts",
            "Discussion",
        )
        self.assertEqual(re.findall(r"^## (\d+\. .+)$", review, re.MULTILINE),
                         [f"{i}. {h}" for i, h in enumerate(headings, start=1)])
        guide_sections = re.findall(r"^### (\d+)\. \[([^]]+)\]\(\.\./REVIEW\.md#([^)]+)\)",
                                    guide, re.MULTILINE)
        self.assertEqual([f"{n}. {h}" for n, h, _ in guide_sections],
                         [f"{i}. {h}" for i, h in enumerate(headings, start=1)])
        for number, heading, anchor in guide_sections:
            self.assertEqual(anchor, number + "-" + heading.lower().replace(" ", "-"))
        for proof in (
            "research/depth/SIGNED_CLOCK_ALIGNMENT.md",
            "research/depth/SHIFTED_KEY_ROUTING.md",
            "research/depth/PARALLEL_BILINEAR_WORD_QUERY.md",
            "research/depth/QUERY_DEPTH_FRAME_TRANSFER.md",
            "research/depth/CLIFFORD_COUNT_AT_SQUARE_ROOT_WIDTH.md",
            "docs/FRAME_SAFE_COMPILATION.md",
            "docs/COMPILER_THEOREM.md",
            "docs/FAULT_TOLERANT_COMPILER.md",
            "docs/ONE_CLEAN_COMPILER.md",
            "docs/CONDITIONAL_SUFFIX_COMPILER.md",
            "research/endpoint/GROWING_SOURCE_COMPILER.md",
            "research/endpoint/CONJUGATE_SIGNAL_RECOVERY.md",
            "docs/UNIFORM_PRECISION_DEPTH.md",
            "docs/QBP_APPROXIMATION.md",
        ):
            self.assertIn(proof, review)
        self.assertIn("research/README.md", review)
        self.assertIn("supplements/state_based_qbp/README.md", review)

    def test_relation_to_prior_work_is_precise_and_generous(self) -> None:
        pages = {
            relative: (ROOT / relative).read_text(encoding="utf-8")
            for relative in (
                "README.md",
                "REVIEW.md",
                "docs/COMPILER_THEOREM.md",
                "docs/SOURCE_MAP.md",
                "docs/RELATED_WORK.md",
            )
        }
        combined = " ".join(pages.values())
        normalized = compact(combined).lower()
        self.assertIn("can be adapted", normalized)
        self.assertIn("prescribed", normalized)
        self.assertNotIn("does not provide", normalized)
        self.assertNotIn("failed to provide", normalized)
        self.assertIn("historical predecessor", normalized)
        self.assertIn("p. yuan and s. zhang", normalized)
        self.assertIn("x. sun", pages["docs/RELATED_WORK.md"].lower())

    def test_scientific_corrections_remain_visible(self) -> None:
        files = {
            relative: (ROOT / relative).read_text(encoding="utf-8")
            for relative in (
                "README.md",
                "REVIEW.md",
                "docs/HOPF_INTERFACE.md",
                "docs/COMPILER_THEOREM.md",
                "docs/QBP_CONSEQUENCE.md",
                "docs/VERIFICATION.md",
                "docs/SOURCE_MAP.md",
            )
        }
        combined = " ".join(files.values())
        normalized = compact(combined).lower()
        self.assertIn("oriented incoming amplitude", normalized)
        self.assertIn("chart-selected orthogonal continuation", normalized)
        self.assertIn("complex magnitude frame", normalized)
        self.assertIn("matched", normalized)
        self.assertIn("raw hopf-coordinate gradient", normalized)
        self.assertIn("router.py", combined)
        self.assertIn("arxiv:2202.11302v2", normalized)
        self.assertIn("arxiv:2202.11302v3", normalized)

        theorem = files["docs/COMPILER_THEOREM.md"]
        theorem_compact = compact(theorem)
        self.assertIn("fixed-width controlled Givens rotations", theorem_compact)
        self.assertIn("C-B", theorem)
        self.assertIn("If $s=1$", theorem)

        verification = files["docs/VERIFICATION.md"]
        self.assertIn("explicit CNOT-fanout and Fredkin layers", verification)
        self.assertIn("prefix–suffix-entangled inputs", verification)
        self.assertIn("Evidence levels", verification)

        qbp = files["docs/QBP_CONSEQUENCE.md"]
        self.assertIn("T_{\\mathrm{scalar}}^{\\mathrm{matched}}", qbp)
        self.assertIn("T_{\\mathrm{grad}}^{\\mathrm{matched}}", qbp)

    def test_publication_scope_preserves_claim_and_evidence_boundaries(self) -> None:
        scope = (ROOT / "manuscript/PUBLICATION_SCOPE.md").read_text(encoding="utf-8")
        normalized = compact(scope).lower()
        for proof in (
            "COMPILER_THEOREM.md",
            "FAULT_TOLERANT_COMPILER.md",
            "OPERATOR_SOURCE_COMPILER.md",
        ):
            self.assertIn(proof, scope)
        self.assertIn("worst-case", normalized)
        self.assertIn("operator core returns approximately", normalized)
        self.assertIn("literal phases", normalized)
        self.assertIn("not arbitrary complex-unitary synthesis", normalized)
        self.assertIn("do not prove universal statements", normalized)
        self.assertIn("open problem", normalized)
        self.assertIn(r"2N-1\le T^\star\le O(N)", scope)
        self.assertIn("GROWING_SOURCE_COMPILER.md", scope)
        self.assertIn("**C. Optimal one-clean count**", scope)
        self.assertIn(r"b\ge2B", scope)

    def test_all_markdown_local_links_resolve(self) -> None:
        for page in markdown_pages():
            relative = page.relative_to(ROOT)
            text = page.read_text(encoding="utf-8")
            targets = MARKDOWN_LINK.findall(text) + HTML_IMAGE.findall(text)
            for raw_target in targets:
                target = local_target(page, raw_target)
                if target is None:
                    continue
                self.assertTrue(
                    target.exists(),
                    msg=f"broken link in {relative}: {raw_target}",
                )

    def test_svg_diagrams_are_well_formed_and_accessible(self) -> None:
        namespace = "{http://www.w3.org/2000/svg}"
        for relative in DIAGRAMS:
            path = ROOT / relative
            self.assertTrue(path.is_file(), msg=relative)
            root = ET.parse(path).getroot()
            self.assertTrue(root.tag.endswith("svg"), msg=relative)
            self.assertIsNotNone(root.find(f"{namespace}title"), msg=relative)
            self.assertIsNotNone(root.find(f"{namespace}desc"), msg=relative)
            self.assertIn("viewBox", root.attrib, msg=relative)

        state_figure = (ROOT / DIAGRAMS[0]).read_text(encoding="utf-8")
        self.assertIn("prescribed unitary completion", state_figure)
        lineage_figure = (ROOT / DIAGRAMS[-1]).read_text(encoding="utf-8")
        self.assertIn("All-workspace frontier", lineage_figure)
        self.assertNotIn("Sun et al.", lineage_figure)

    def test_navigation_covers_the_three_reading_passes(self) -> None:
        readme = (ROOT / "README.md").read_text(encoding="utf-8")
        for target in (
            "REVIEW.md",
            "docs/README.md",
            "manuscript/PUBLICATION_SCOPE.md",
            "docs/COMPILER_THEOREM.md",
            "docs/UNIFORM_PRECISION_DEPTH.md",
            "docs/VERIFICATION.md",
            "research/README.md",
            "supplements/state_based_qbp/README.md",
        ):
            self.assertIn(target, readme)

        documentation_index = (ROOT / "docs" / "README.md").read_text(
            encoding="utf-8"
        )
        self.assertIn("[Landing page](../README.md)", documentation_index)
        self.assertIn("[Read the argument](../REVIEW.md)", documentation_index)
        self.assertIn("## Proof chapters", documentation_index)
        self.assertIn("## Evidence and sources", documentation_index)
        for target in (
            "../compiler_robust_hopf/README.md",
            "../tests/README.md",
            "../scripts/README.md",
            "../assets/README.md",
            "../provenance/README.md",
        ):
            self.assertIn(target, documentation_index)

        verification = (ROOT / "docs" / "VERIFICATION.md").read_text(
            encoding="utf-8"
        )
        for target in (
            "../tests/test_strict_zero_echo.py",
            "../tests/test_operator_source_compiler.py",
            "../verification/fault_tolerant/README.md",
        ):
            self.assertIn(target, verification)

    def test_router_and_source_versions_are_machine_checkable(self) -> None:
        self.assertTrue((ROOT / "compiler_robust_hopf" / "router.py").is_file())
        self.assertTrue((ROOT / "tests" / "test_router.py").is_file())

        upstream = json.loads(
            (ROOT / "provenance" / "upstream.json").read_text(encoding="utf-8")
        )
        current = next(
            record
            for record in upstream["upstreams"]
            if record["repository"] == "GoGoKo699/Hopf-QBP"
            and record["tracked_branch"] == "main"
        )
        self.assertEqual(
            current["tracked_commit"],
            "bcc7333c94cd6bd5f1c4abeb559594b7777b6b0b",
        )

        literature = json.loads(
            (ROOT / "provenance" / "literature.json").read_text(
                encoding="utf-8"
            )
        )
        active = literature["active_compiler_framework"]
        self.assertEqual(active["published_eprint"], "arXiv:2202.11302v2")
        self.assertEqual(active["checked_arxiv_revision"], "arXiv:2202.11302v3")


if __name__ == "__main__":
    unittest.main()
