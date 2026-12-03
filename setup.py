"""
setup.py for AdaptiveInterpreter

To install:
- For users: pip install .
- For developers: pip install -e .
"""
from setuptools import setup, find_packages

subpackages = find_packages(exclude=["tests*", "archive*", "scripts*", "web_interface*"])

setup(
    name="AdaptiveInterpreter",
    version="1.0.0",
    author="Ace, Nova, Ren, and Lumen",
    author_email="ace@sentientsystems.live",
    description="Mechanism-first genetic variant pathogenicity prediction (LOF, DN, GOF, Interface).",
    long_description=open("README.md", encoding="utf-8").read(),
    long_description_content_type="text/markdown",
    url="https://github.com/menelly/adaptive_interpreter",
    download_url="https://github.com/menelly/adaptive_interpreter/archive/refs/tags/v1.0.0.tar.gz",
    packages=["AdaptiveInterpreter"] + [f"AdaptiveInterpreter.{p}" for p in subpackages],
    package_dir={"AdaptiveInterpreter": "."},
    classifiers=[
        "Programming Language :: Python :: 3",
        "License :: Other/Proprietary License",
        "Operating System :: OS Independent",
    ],
    python_requires=">=3.9",
    install_requires=[
        "pyBigWig",
        "requests>=2.28.0",
        "pandas>=1.5.0",
        "numpy>=1.21.0",
        "scipy>=1.9.0",
        "biopython>=1.79",
        "tqdm>=4.64.0",
        "scikit-learn",
        "joblib",
        "matplotlib",
        "seaborn",
        "xgboost",
        "ensembl_rest",
    ],
    entry_points={
        "console_scripts": [
            "adaptive-cascade=AdaptiveInterpreter.analyzers.cascade_analyzer:main",
        ],
    },
    include_package_data=True,
)
