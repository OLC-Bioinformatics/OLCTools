#!/usr/bin/env python
from setuptools import setup, find_packages

setup(
    name="OLCTools",
    version="1.4.1",
    packages=find_packages(),
    include_package_data=True,
    package_data={
        "olctools.database_setup": ["sequence.txt", "renaming.csv"],
    },
    url="https://github.com/OLC-Bioinformatics/OLCTools",
    extras_require={
        "database-setup": [
            "bakta>=1.8",
            "gtdbtk>=2.4",
            "chromedriver-autoinstaller",
            "cryptography",
            "rauth",
            "selenium",
        ],
    },
)
