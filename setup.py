import pathlib

from setuptools import setup

setup(
    name="basisgen",
    version="2.0.0a3",
    description="Operator bases of effective field theories: counting and "
                "explicit off-shell bases in d dimensions",
    long_description=(pathlib.Path(__file__).parent / "README.md").read_text(encoding="utf-8"),
    long_description_content_type="text/markdown",
    url="https://github.com/jccriado/basisgen",
    author="Juan Carlos Criado",
    author_email="jccriadoalamo@ugr.es",
    license="MIT",
    packages=["basisgen", "basisgen.webapp"],
    package_data={"basisgen": ["schema/*.json"], "basisgen.webapp": ["static/*"]},
    entry_points={"console_scripts": ["basisgen-webapp = basisgen.webapp:main"]},
    python_requires=">=3.10",
    install_requires=["sympy"],
    extras_require={
        # the test suite: numpy for the 4D oracles, jsonschema for the schema checks
        "test": ["pytest", "numpy", "jsonschema"],
        # faster exact arithmetic: sympy uses gmpy2 when it is installed
        "fast": ["gmpy2"],
        # the relations of the operators in 4D (`ExplicitBasis.in_4D`)
        "4d": ["numpy"],
        # the API documentation: python docs/build_api.py
        "docs": ["pdoc"],
    },
    classifiers=[
        "Intended Audience :: Science/Research",
        "License :: OSI Approved :: MIT License",
        "Operating System :: OS Independent",
        "Programming Language :: Python :: 3",
        "Programming Language :: Python :: 3.10",
        "Programming Language :: Python :: 3.11",
        "Programming Language :: Python :: 3.12",
        "Topic :: Scientific/Engineering :: Mathematics",
        "Topic :: Scientific/Engineering :: Physics",
    ],
)
