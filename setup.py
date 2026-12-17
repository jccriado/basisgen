from setuptools import setup

setup(
    name="basisgen",
    version="2.0.0a1",
    description="Operator bases of effective field theories: counting and "
                "explicit off-shell bases in d dimensions",
    url="https://github.com/jccriado/basisgen",
    author="Juan Carlos Criado",
    author_email="jccriadoalamo@ugr.es",
    license="MIT",
    packages=["basisgen"],
    package_data={"basisgen": ["schema/*.json"]},
    python_requires=">=3.10",
    install_requires=["sympy"],
    extras_require={
        # the test suite: numpy for the 4D oracles, jsonschema for the schema checks
        "test": ["pytest", "numpy", "jsonschema"],
        # faster exact arithmetic: sympy uses gmpy2 when it is installed
        "fast": ["gmpy2"],
    },
    classifiers=[
        "Intended Audience :: Science/Research",
        "License :: OSI Approved :: MIT License",
        "Operating System :: OS Independent",
        "Programming Language :: Python :: 3",
        "Topic :: Scientific/Engineering :: Mathematics",
        "Topic :: Scientific/Engineering :: Physics",
    ],
)
