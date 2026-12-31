"""Verify that the README's Python examples use bundled RNA configs."""

import re
import unittest
from pathlib import Path


class TestReadmeConfigPaths(unittest.TestCase):
    def test_readme_examples_use_configs_available_at_checkout(self) -> None:
        repo_root = Path(__file__).resolve().parents[2]
        readme = (repo_root / "README.md").read_text(encoding="utf-8")
        examples = (
            ("RNA-seq Workflow", "load_workflow_config"),
            ("Configuration", "load_mapping_from_file"),
        )

        for heading, loader in examples:
            with self.subTest(example=heading):
                _, _, section = readme.partition(f"\n### {heading}\n")
                section, _, _ = section.partition("\n### ")
                _, _, block = section.partition("```python\n")
                snippet, _, _ = block.partition("```")
                match = re.search(rf"\b{loader}\(\s*['\"]([^'\"]+)['\"]", snippet)
                self.assertIsNotNone(match, f"{heading} must show a literal config path")
                path = Path(match[1])
                self.assertFalse(path.is_absolute(), f"{heading} uses an absolute path")
                self.assertTrue((repo_root / path).is_file(), f"{heading} config is missing: {path}")
