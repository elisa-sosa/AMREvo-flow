#!/usr/bin/env python3
"""Regression checks for TSV parsing at the Nextflow workflow boundary."""

from pathlib import Path
import unittest


ROOT = Path(__file__).resolve().parents[1]


class NextflowTsvContractTests(unittest.TestCase):
    def test_prepared_sample_tsv_readers_use_unquoted_tsv(self) -> None:
        """Prepared outputs use their fixed schema instead of NFS header inference."""
        workflow = (ROOT / "main.nf").read_text()
        parser = ".splitCsv(header: resolvedSampleColumns(), skip: 1, sep: '\\t')"
        self.assertEqual(workflow.count(parser), 2)
        self.assertNotIn(".splitCsv(header: true", workflow)

    def test_phylogeny_jobs_use_their_fixed_schema(self) -> None:
        workflow = (ROOT / "subworkflows" / "phylogeny.nf").read_text()
        self.assertIn(
            ".splitCsv(header: phylogenyJobColumns(), skip: 1, sep: '\\t')",
            workflow,
        )
        self.assertNotIn(".splitCsv(header: true", workflow)

    def test_retry_overwrites_run_scoped_technical_reports(self) -> None:
        config = (ROOT / "nextflow.config").read_text()
        self.assertEqual(config.count("overwrite = true"), 4)

    def test_multiqc_normalises_versioned_data_directory(self) -> None:
        module = (ROOT / "modules" / "reporting.nf").read_text()
        self.assertIn("-type d -name '*_data' -print -quit", module)
        self.assertIn('mv "${multiqc_data_dir}" multiqc_data', module)
        self.assertNotIn("mv multiqc_output/multiqc_data", module)

    def test_pipefail_tasks_do_not_use_head_for_first_line(self) -> None:
        sources = [
            ROOT / "modules" / "isolate.nf",
            ROOT / "modules" / "sweep.nf",
            ROOT / "bin" / "assess_illumina_qc.sh",
        ]
        for source in sources:
            with self.subTest(source=source.name):
                self.assertNotIn("| head -n 1", source.read_text())


if __name__ == "__main__":
    unittest.main()
