from pathlib import Path
from setuptools import setup, find_packages

readme_path = Path(__file__).parent / "README.md"
long_desc = readme_path.read_text(encoding="utf-8") if readme_path.exists() else ""

setup(
    name="q2-bugbase",
    version="0.1.0",
    packages=find_packages(),
    package_data={"q2_bugbase": ["data/*.tsv.gz"]},
    author="LaBiOmics / UMC",
    author_email="bioinformatics@labiomics.org",
    description="Official QIIME 2 plugin for BugBase microbial high-level phenotype prediction.",
    long_description=long_desc,
    long_description_content_type="text/markdown",
    license="BSD-3-Clause",
    url="https://github.com/LaBiOmics/q2-bugbase",
    entry_points={
        'qiime2.plugins': ['q2-bugbase=q2_bugbase.plugin_setup:plugin'],
        'console_scripts': ['q2-bugbase-check=q2_bugbase._check:check_environment']
    },
    include_package_data=True,
    zip_safe=False
)


