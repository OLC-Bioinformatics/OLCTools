#!/usr/bin/env python3

"""
Sets up the required databases for the COWBAT pipeline
"""

# Standard imports
from argparse import ArgumentParser
import csv
from datetime import datetime
from glob import glob
import gzip
import hashlib
import importlib.util
import json
import logging
import os
import re
import shlex
import shutil
import ssl
import tarfile
import tempfile
import time
from typing import (
    Any,
    Optional
)
import urllib.parse
import urllib.request
import zipfile

# Third-party imports
from olctools.accessoryFunctions.accessoryFunctions import (
    combinetargets,
    run_subprocess,
)
from olctools.accessoryFunctions.metadata import CustomBox
from olctools.database_setup import get_mlst

__author__ = 'adamkoziol'

STEC_FASTA_URL = (
    'https://raw.githubusercontent.com/OLC-Bioinformatics/PoreSippR-GUI/'
    '121cdb065f46f71dc4e39ff6da98ce2f6c414915/PoreSippRDB_240509.fasta'
)
FRDR_MASH_DATABASE_URL = (
    'https://www.frdr-dfdr.ca/repo/files/1/published/publication_1911/'
    'submitted_data/RefSeq_bacteria_v237.msh'
)
FRDR_MASH_DATABASE_SHA256 = (
    'a7574577cc6874ae69c47fbfc820a7d1a9aaccd719723e7fa1f17e044489d47d'
)
FRDR_MASH_REPORT_URL = (
    'https://www.frdr-dfdr.ca/repo/files/1/published/publication_1911/'
    'submitted_data/assembly_report.txt'
)
FRDR_MASH_REPORT_SHA256 = (
    '493527dc1271a7307c8d3bfa10a121c254fa4313d54b67d14e3eaa7491f9ea8e'
)
BAKTA_DB_SCHEMA_VERSION = 6
BAKTA_DB_IMAGE = (
    'oschwengers/bakta@sha256:'
    'cce1ab4c9f4eb1905f49f74ff15d4fa279af0c8db5c9956a49072d08dc635a61'
)
BAKTA_DB_REQUIRED_FILES = (
    'antifam.h3f',
    'antifam.h3i',
    'antifam.h3m',
    'antifam.h3p',
    'bakta.db',
    'expert-protein-sequences.dmnd',
    'ncRNA-genes.i1f',
    'ncRNA-genes.i1i',
    'ncRNA-genes.i1m',
    'ncRNA-genes.i1p',
    'ncRNA-regions.i1f',
    'ncRNA-regions.i1i',
    'ncRNA-regions.i1m',
    'ncRNA-regions.i1p',
    'oric.fna',
    'orit.fna',
    'pfam.h3f',
    'pfam.h3i',
    'pfam.h3m',
    'pfam.h3p',
    'rfam-go.tsv',
    'rRNA.i1f',
    'rRNA.i1i',
    'rRNA.i1m',
    'rRNA.i1p',
    'sorf.dmnd',
    'psc.dmnd',
)
BAKTA_DB_AMRFINDER_REQUIRED_FILES = (
    'AMR.LIB.h3f',
    'AMR.LIB.h3i',
    'AMR.LIB.h3m',
    'AMR.LIB.h3p',
    'AMRProt.fa.phr',
    'AMRProt.fa.pin',
    'AMRProt.fa.psq',
    'database_format_version.txt',
    'fam.tsv',
    'taxgroup.tsv',
    'version.txt',
)
GENESEEKR_FIGSHARE_FILE_ID = '70124430'
CONFINDR_MASH_SKETCH_URL = (
    'https://github.com/OLC-Bioinformatics/ConFindr/raw/master/'
    'refseq_sketch/refseq.msh'
)
DEFAULT_CA_BUNDLE = '/etc/ssl/certs/ca-certificates.crt'
SIXTEENS_REFSEQ_DIRECTORY = 'sixteens_refseq'
SIXTEENS_EFETCH_URL = (
    'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi'
)
SIXTEENS_FETCH_BATCH_SIZE = 500
SIXTEENS_FETCH_INTERVAL_SECONDS = 0.34
SIXTEENS_SEQUENCE_FILE = os.path.join(
    os.path.dirname(__file__), 'sequence.txt'
)
SIXTEENS_RENAMING_FILE = os.path.join(
    os.path.dirname(__file__), 'renaming.csv'
)
KMA_INDEX_SUFFIXES = (
    '.name', '.length.b', '.seq.b', '.comp.b'
)
logger = logging.getLogger(__name__)


class DatabaseSetup:
    """
    Run the necessary database setup methods
    """

    def __init__(
        self,
        database_path=None,
        credentials=None,
        overwrite=False,
        enterobase=False,
        ca_bundle=DEFAULT_CA_BUNDLE,
    ):
        # Create class variables from arguments
        self.database_root_path = self._expand_path(database_path)
        self.database_path = self.database_root_path

        # Create the database_path if required
        os.makedirs(self.database_root_path, exist_ok=True)

        # Ensure that the database path was created successfully
        assert os.path.isdir(self.database_root_path)

        # Set the path of the credentials file
        self.credentials = self._expand_path(
            credentials
        ) if credentials else None

        # Determine whether files should be overwritten
        self.overwrite = overwrite
        assert isinstance(
            self.overwrite, bool), (
                f'Overwrite variable must be a Boolean. You provided '
                f'"{self.overwrite}" ' f'with type {type(self.overwrite)}'
            )

        # Determine whether Enterobase is to be used for the downloads
        self.enterobase = enterobase
        self.ca_bundle: str = self._expand_path(ca_bundle)

        # Set the MLST database names for desired genera
        self.genus_dict = {
            'Escherichia': 'ecoli',
            'Salmonella': 'senterica',
            'Yersinia': 'yersinia'
        }

        # Create a context to allow for disabling SSL verifying
        self.context = ssl.create_default_context()
        self.context.check_hostname = False
        self.context.verify_mode = ssl.CERT_NONE

    @staticmethod
    def _expand_path(path):
        """
        Expand user and relative paths to absolute paths.
        """
        return os.path.abspath(os.path.expanduser(path))

    def cowbat(self):
        """
        Backwards-compatible entry point for the full COWBAT database suite.
        """
        self.install(analysis_type='cowbat')

    def install(
        self,
        analysis_type: str,
        geneseekr_source: Optional[str] = None,
    ) -> None:
        """Install the reference databases used by Teacup or COWBAT.

        ``geneseekr_source`` may point to a locally curated ``GeneSeekr``
        directory, overriding the published Figshare archive.
        """
        analysis_type = analysis_type.casefold()
        if analysis_type not in {'teacup', 'cowbat'}:
            raise ValueError(
                "analysis_type must be either 'teacup' or 'cowbat'"
            )
        version = datetime.now().strftime('%y%m%d')
        self.database_path = os.path.join(
            self.database_root_path,
            f'{analysis_type}-{version}',
        )
        os.makedirs(self.database_path, exist_ok=True)
        self._validate_credentials()
        if geneseekr_source:
            self._install_geneseekr_source(source=geneseekr_source)
        elif self.overwrite or not self._has_geneseekr_targets():
            self.geneseekr_targets(database_path=self.database_path)
        self._validate_geneseekr_database()

        logger.info('Installing %s databases', analysis_type)
        self._run_method_if_needed(
            self.sipprverse_targets,
            '.sipprverse_targets.complete',
        )
        self._run_method_if_needed(
            self.sixteens_refseq_targets,
            '.sixteens_refseq.complete',
        )
        stec_fasta = os.path.join(
            self.database_path,
            'shiga_toxin',
            'PoreSippRDB_240509.fasta',
        )
        if self.overwrite or not self._is_valid_fasta(path=stec_fasta):
            self.shiga_toxin_targets(database_path=self.database_path)
        self._run_method_if_needed(
            self.confindr_targets,
            'ConFindr',
            'ConFindr',
        )
        self._run_method_if_needed(
            self.rmlst,
            'rMLST',
            self.credentials,
        )
        self._run_method_if_needed(
            self.bakta_database,
            'bakta',
            self.ca_bundle,
        )
        self.mash(self.database_path)
        self._run_method_if_needed(self._mlst_wrapper, 'MLST')

        if analysis_type == 'cowbat':
            self._run_method_if_needed(
                self.gtdbtk_database,
                'gtdbtk',
                self.ca_bundle,
            )
            for database in ('resfinder', 'virulence'):
                self._run_method_if_needed(
                    self._cge_db_downloader_wrapper,
                    database,
                    database,
                )

        logger.warning(
            'Tool-managed reference databases are not downloaded by this '
            'script: MetaPhlAn, MOB-suite, PHASTEST, SISTR, and ECtyper. '
            'Provision these with their respective tools before running the '
            'corresponding analyses.'
        )
        self.download_date()
        logger.info('Database suite installed at %s', self.database_path)

    def _validate_credentials(self) -> None:
        """Validate the PubMLST/ConFindr credential file before downloads."""
        if not self.credentials:
            raise ValueError(
                'A credentials directory containing secret.txt is required '
                'for rMLST and ConFindr database setup.'
            )
        secret_file = os.path.join(self.credentials, 'secret.txt')
        if not os.path.isfile(secret_file):
            raise FileNotFoundError(
                f'Required credentials file does not exist: {secret_file}'
            )
        required_modules = (
            'chromedriver_autoinstaller',
            'cryptography',
            'rauth',
            'selenium',
        )
        missing_modules = [
            module
            for module in required_modules
            if importlib.util.find_spec(module) is None
        ]
        if missing_modules:
            raise RuntimeError(
                'rMLST authentication dependencies are missing: '
                f'{", ".join(missing_modules)}. Install them with '
                "'pip install OLCTools[database-setup]' before running "
                'the database installer.'
            )

    def _install_geneseekr_source(self, *, source: str) -> None:
        """Copy a user-provided curated GeneSeekr tree into the DB root."""
        source_path = self._expand_path(source)
        if not os.path.isdir(source_path):
            raise FileNotFoundError(
                f'GeneSeekr source directory does not exist: {source_path}'
            )
        target_path = os.path.join(self.database_path, 'GeneSeekr')
        if os.path.realpath(source_path) == os.path.realpath(target_path):
            return
        shutil.copytree(source_path, target_path, dirs_exist_ok=True)

    def _validate_geneseekr_database(self) -> None:
        """Require at least one genus-specific target FASTA for GeneSeekr."""
        if not self._has_geneseekr_targets():
            raise FileNotFoundError(
                'GeneSeekr target FASTAs are missing after the Figshare '
                'download. Verify the archive contents or supply '
                '--geneseekr-source with a curated GeneSeekr/<Genus> FASTA '
                'tree.'
            )

    def _has_geneseekr_targets(self) -> bool:
        """Return whether a genus directory contains a target FASTA."""
        target_path = os.path.join(self.database_path, 'GeneSeekr')
        fasta_patterns = ('*.fa', '*.fas', '*.fasta', '*.fna', '*.fsa', '*.tfa')
        target_fastas = [
            fasta
            for pattern in fasta_patterns
            for fasta in glob(os.path.join(target_path, '*', pattern))
        ]
        return any(
            self._is_valid_fasta(path=fasta)
            for fasta in target_fastas
        )

    def geneseekr_targets(self, *, database_path: str) -> None:
        """Download and extract the published GeneSeekr target archive."""
        self.custom_databases(
            database_path=database_path,
            database_name='GeneSeekr',
            download_id=GENESEEKR_FIGSHARE_FILE_ID,
            compression='tar.gz',
            complete=True,
        )

    @staticmethod
    def _is_valid_fasta(*, path: str) -> bool:
        """Return whether a non-empty FASTA with at least one header exists."""
        try:
            if os.path.getsize(path) <= 100:
                return False
            with open(path, 'r', encoding='utf-8') as fasta:
                return any(line.startswith('>') for line in fasta)
        except (OSError, UnicodeError):
            return False

    @staticmethod
    def _is_fasta_with_sequence(*, path: str) -> bool:
        """Return whether a FASTA contains a header and sequence data."""
        try:
            has_header = False
            has_sequence = False
            with open(path, 'r', encoding='utf-8') as fasta:
                for line in fasta:
                    if line.startswith('>'):
                        if has_header and has_sequence:
                            return True
                        has_header = True
                        has_sequence = False
                    elif has_header and line.strip():
                        has_sequence = True
            return has_header and has_sequence
        except (OSError, UnicodeError):
            return False

    @staticmethod
    def _is_nonempty_file(path: str) -> bool:
        """Return whether a path is a non-empty regular file."""
        try:
            return os.path.isfile(path) and os.path.getsize(path) > 0
        except OSError:
            return False

    @classmethod
    def _has_kma_index(cls, prefix: str) -> bool:
        """Return whether all required KMA index components are present."""
        return all(
            cls._is_nonempty_file(f'{prefix}{suffix}')
            for suffix in KMA_INDEX_SUFFIXES
        )

    @classmethod
    def _directory_has_nonempty_files(
        cls,
        directory: str,
        *,
        ignored_files: tuple[str, ...] = (),
    ) -> bool:
        """Return whether a directory tree contains a non-empty data file."""
        if not os.path.isdir(directory):
            return False
        for root, _, filenames in os.walk(directory):
            for filename in filenames:
                if filename not in ignored_files and cls._is_nonempty_file(
                    os.path.join(root, filename)
                ):
                    return True
        return False

    def shiga_toxin_targets(self, *, database_path: str) -> None:
        """Download the pinned PoreSippR Shiga toxin operon FASTA."""
        output_directory = os.path.join(database_path, 'shiga_toxin')
        output_path = os.path.join(
            output_directory,
            'PoreSippRDB_240509.fasta',
        )
        temporary_path = output_path + '.download'
        os.makedirs(output_directory, exist_ok=True)

        try:
            with urllib.request.urlopen(
                STEC_FASTA_URL,
                context=self.context,
                timeout=60,
            ) as response:
                with open(temporary_path, 'wb') as output_file:
                    shutil.copyfileobj(response, output_file)
            if not DatabaseSetup._is_valid_fasta(path=temporary_path):
                raise RuntimeError(
                    'The PoreSippR Shiga toxin FASTA download is invalid.'
                )
            os.replace(temporary_path, output_path)
        finally:
            if os.path.exists(temporary_path):
                os.remove(temporary_path)

    def _run_method_if_needed(self, method, folder, *args):
        """
        Run the provided method if the database payload is incomplete or
        overwrite is True.
        """
        if self.overwrite or not self._database_is_complete(folder):
            logger.info('%s is missing or incomplete; running setup', folder)
            if folder == 'rMLST':
                marker_path = os.path.join(
                    self.database_path, 'rMLST', 'complete'
                )
                source_profile = os.path.join(
                    self.database_path, 'rMLST', 'profile.txt'
                )
                source_fasta = os.path.join(
                    self.database_path, 'rMLST', 'rMLST_combined.fasta'
                )
                source_is_complete = (
                    self._is_nonempty_file(source_profile)
                    and os.path.getsize(source_profile) > 100
                    and self._is_valid_fasta(path=source_fasta)
                )
                if os.path.isfile(marker_path) and not source_is_complete:
                    os.remove(marker_path)
            method(self.database_path, *args)
        else:
            logger.info('%s is complete; skipping setup', folder)

    def _database_is_complete(self, folder: str) -> bool:
        """Validate a component's completion marker and expected payload."""
        path = os.path.join(self.database_path, folder)
        if folder.startswith('.') and folder.endswith('.complete'):
            if not os.path.isfile(path):
                return False
            if folder == '.sipprverse_targets.complete':
                return all(
                    self._directory_has_nonempty_files(
                        os.path.join(self.database_path, database)
                    )
                    for database in ('sixteens_full', 'GDCS')
                )
            if folder == '.sixteens_refseq.complete':
                return self._sixteens_refseq_is_complete(path)
            return True

        if folder == 'ConFindr':
            return (
                self._is_nonempty_file(
                    os.path.join(path, 'refseq.msh')
                )
                and all(
                    self._is_valid_fasta(
                        path=os.path.join(
                            path, f'{genus}_db_cgderived.fasta'
                        )
                    )
                    for genus in ('Escherichia', 'Salmonella', 'Listeria')
                )
            )

        if folder == 'rMLST':
            profile_paths = (
                os.path.join(path, 'profile.txt'),
                os.path.join(self.database_path, 'rmlst', 'profile.txt'),
            )
            kma_prefix = os.path.join(
                self.database_path, 'rmlst', 'rmlst'
            )
            return (
                os.path.isfile(os.path.join(path, 'complete'))
                and all(
                    self._is_nonempty_file(profile_path)
                    and os.path.getsize(profile_path) > 100
                    for profile_path in profile_paths
                )
                and self._has_kma_index(kma_prefix)
            )

        if folder == 'bakta':
            return self._is_valid_bakta_database(
                os.path.join(path, 'db')
            )

        if folder == 'gtdbtk':
            return self._is_valid_gtdbtk_database(
                os.path.join(path, 'release_data')
            )

        if folder == 'MLST':
            genera = (
                'Escherichia', 'Salmonella', 'Yersinia', 'Campylobacter',
                'Cronobacter', 'Listeria', 'Bacillus', 'Staphylococcus',
                'Vibrio',
            )
            return all(
                os.path.isfile(os.path.join(path, genus, 'complete'))
                and self._directory_has_nonempty_files(
                    os.path.join(path, genus),
                    ignored_files=('complete',),
                )
                for genus in genera
            )

        if folder in {'resfinder', 'virulence'}:
            return self._is_valid_fasta(
                path=os.path.join(path, 'combinedtargets.fasta')
            )

        return self._directory_has_nonempty_files(path)

    def _sixteens_refseq_is_complete(self, marker_path: str) -> bool:
        """Validate the updated 16S reference tree and its source versions."""
        try:
            with open(marker_path, encoding='utf-8') as marker_file:
                marker = json.load(marker_file)
            if (
                not isinstance(marker, dict)
                or marker.get('sources') != self._sixteens_source_manifest()
            ):
                return False
        except (OSError, ValueError, TypeError):
            return False

        reference_path = os.path.join(
            self.database_path,
            SIXTEENS_REFSEQ_DIRECTORY,
            'sixteens_full',
        )
        bait_path = os.path.join(
            reference_path, 'bait', 'bacterial_filtered.fa'
        )
        genus_fastas = glob(
            os.path.join(reference_path, 'genera', '*', '*.fa')
        )
        accession_count = marker.get('accessions')
        genus_count = marker.get('genera')
        return (
            type(accession_count) is int
            and accession_count > 0
            and type(genus_count) is int
            and genus_count == len(genus_fastas)
            and self._is_fasta_with_sequence(path=bait_path)
            and bool(genus_fastas)
            and all(
                self._is_fasta_with_sequence(path=fasta)
                for fasta in genus_fastas
            )
        )

    @classmethod
    def _is_valid_bakta_database(cls, database_path: str) -> bool:
        """Validate Bakta metadata, schema, and required full DB payload."""
        try:
            with open(
                os.path.join(database_path, 'version.json'),
                encoding='utf-8',
            ) as version_file:
                database_info = json.load(version_file)
        except (ImportError, OSError, ValueError):
            return False

        if not isinstance(database_info, dict):
            return False
        try:
            major = int(database_info['major'])
            minor = int(database_info['minor'])
        except (KeyError, TypeError, ValueError):
            return False
        if (
            major != BAKTA_DB_SCHEMA_VERSION
            or minor < 0
            or not database_info.get('date')
            or database_info.get('type') != 'full'
        ):
            return False

        if not all(
            cls._is_nonempty_file(os.path.join(database_path, filename))
            for filename in BAKTA_DB_REQUIRED_FILES
        ):
            return False

        dependencies = database_info.get('dependencies')
        if not isinstance(dependencies, list):
            return False
        amrfinder_release = next(
            (
                dependency.get('release')
                for dependency in dependencies
                if isinstance(dependency, dict)
                and dependency.get('name') == 'AMRFinderPlus'
            ),
            None,
        )
        if not isinstance(amrfinder_release, str) or not amrfinder_release:
            return False

        amrfinder_root = os.path.realpath(
            os.path.join(database_path, 'amrfinderplus-db')
        )
        amrfinder_database = os.path.realpath(
            os.path.join(amrfinder_root, 'latest')
        )
        if (
            os.path.dirname(amrfinder_database) != amrfinder_root
            or os.path.basename(amrfinder_database) != amrfinder_release
            or not all(
                cls._is_nonempty_file(
                    os.path.join(amrfinder_database, filename)
                )
                for filename in BAKTA_DB_AMRFINDER_REQUIRED_FILES
            )
        ):
            return False

        try:
            with open(
                os.path.join(amrfinder_database, 'version.txt'),
                encoding='utf-8',
            ) as version_file:
                return version_file.read().strip() == amrfinder_release
        except OSError:
            return False

    def bakta_database(
        self,
        database_path: str,
        ca_bundle: str = DEFAULT_CA_BUNDLE,
    ) -> None:
        """Download and validate the full Bakta database."""
        ca_bundle = self._expand_path(ca_bundle)
        if not os.path.isfile(ca_bundle) or not os.access(ca_bundle, os.R_OK):
            raise FileNotFoundError(
                f'CA bundle is missing or unreadable: {ca_bundle}'
            )

        docker_executable = shutil.which('docker')
        if not docker_executable:
            raise RuntimeError(
                'Docker is required to download the Bakta database with the '
                'same pinned runtime image used by COWBAT.'
            )

        output_path = os.path.join(database_path, 'bakta')
        os.makedirs(output_path, exist_ok=True)
        if not os.access(output_path, os.W_OK | os.X_OK):
            raise PermissionError(
                f'Bakta database output directory is not writable: '
                f'{output_path}'
            )

        with tempfile.TemporaryDirectory(
            prefix='.bakta-download-',
            dir=output_path,
        ) as staging_path:
            command = shlex.join([
                docker_executable,
                'run',
                '--rm',
                '-v', f'{staging_path}:/db',
                '-v', f'{ca_bundle}:/etc/ssl/certs/ca-certificates.crt:ro',
                '-e',
                'REQUESTS_CA_BUNDLE=/etc/ssl/certs/ca-certificates.crt',
                '--entrypoint',
                '/bin/bash',
                BAKTA_DB_IMAGE,
                '-c',
                'bakta_db download --type full --output /db',
            ])
            stdout, stderr = run_subprocess(command)
            downloader_output = '\n'.join((stdout or '', stderr or ''))
            if 'AMRFinderPlus failed!' in downloader_output:
                logger.warning(
                    'The Bakta archive was downloaded, but its optional '
                    'AMRFinderPlus update failed. Checking the bundled '
                    'database release before promotion.'
                )

            staged_database_dir = os.path.join(staging_path, 'db')
            if not self._is_valid_bakta_database(staged_database_dir):
                raise RuntimeError(
                    'Bakta database download completed, but the database is '
                    'incomplete or incompatible: '
                    f'{staged_database_dir}'
                )

            database_dir = os.path.join(output_path, 'db')
            backup_path = ''
            if os.path.lexists(database_dir):
                try:
                    with open(
                        os.path.join(database_dir, 'version.json'),
                        encoding='utf-8',
                    ) as version_file:
                        previous_version = json.load(version_file)
                    backup_name = (
                        f'db-v{int(previous_version["major"])}.'
                        f'{int(previous_version["minor"])}'
                    )
                except (OSError, KeyError, TypeError, ValueError):
                    backup_name = f'db-backup-{datetime.now():%y%m%d%H%M%S}'
                backup_path = os.path.join(output_path, backup_name)
                if os.path.lexists(backup_path):
                    backup_path = (
                        f'{backup_path}-{datetime.now():%y%m%d%H%M%S}'
                    )
                os.replace(database_dir, backup_path)

            try:
                os.replace(staged_database_dir, database_dir)
            except OSError:
                if backup_path and not os.path.lexists(database_dir):
                    os.replace(backup_path, database_dir)
                raise

    @classmethod
    def _is_valid_gtdbtk_database(cls, database_path: str) -> bool:
        """Validate GTDB-Tk release metadata and core reference payload."""
        metadata_path = os.path.join(
            database_path, 'metadata', 'metadata.txt'
        )
        if not cls._is_nonempty_file(metadata_path):
            return False
        try:
            with open(metadata_path, encoding='utf-8') as metadata_file:
                metadata = metadata_file.read()
        except OSError:
            return False
        if not re.search(r'(?m)^VERSION_DATA=r\d+$', metadata):
            return False

        required_files = (
            'radii/gtdb_radii.tsv',
            'taxonomy/gtdb_taxonomy.tsv',
        )
        return (
            all(
                cls._is_nonempty_file(os.path.join(database_path, filename))
                for filename in required_files
            )
            and cls._directory_has_nonempty_files(
                os.path.join(database_path, 'msa')
            )
            and cls._directory_has_nonempty_files(
                os.path.join(database_path, 'mrca_red')
            )
        )

    def gtdbtk_database(
        self,
        database_path: str,
        ca_bundle: str = DEFAULT_CA_BUNDLE,
    ) -> None:
        """Download and validate GTDB-Tk data in the suite database tree."""
        ca_bundle = self._expand_path(ca_bundle)
        if not os.path.isfile(ca_bundle) or not os.access(ca_bundle, os.R_OK):
            raise FileNotFoundError(
                f'CA bundle is missing or unreadable: {ca_bundle}'
            )

        executable = shutil.which('download-db.sh')
        if not executable:
            raise RuntimeError(
                'GTDB-Tk download-db.sh is not installed. Run the database '
                'installer in an environment that provides GTDB-Tk.'
            )

        output_path = os.path.join(
            database_path, 'gtdbtk', 'release_data'
        )
        os.makedirs(output_path, exist_ok=True)
        if self._is_valid_gtdbtk_database(output_path):
            return
        archive_path = os.path.join(
            output_path, 'gtdbtk_r226_data.tar.gz'
        )
        if os.path.isfile(archive_path) and os.path.getsize(archive_path) == 0:
            os.remove(archive_path)
        if os.listdir(output_path):
            raise RuntimeError(
                'GTDB-Tk data directory is non-empty but incomplete; move or '
                f'remove it before retrying the download: {output_path}'
            )

        with tempfile.NamedTemporaryFile(
            mode='w',
            encoding='utf-8',
            prefix='olctools-wget-',
            suffix='.conf',
            delete=False,
        ) as wget_config:
            wget_config.write(f'ca_certificate = {ca_bundle}\n')
            wget_config_path = wget_config.name
        command = (
            f'WGETRC={shlex.quote(wget_config_path)} '
            f'{shlex.quote(executable)} {shlex.quote(output_path)}'
        )
        try:
            run_subprocess(command, check=True)
        finally:
            os.remove(wget_config_path)
        if not self._is_valid_gtdbtk_database(output_path):
            raise RuntimeError(
                'GTDB-Tk download completed, but the database is '
                f'incomplete or invalid: {output_path}'
            )

    def sipprverse_full(self):
        """
        Backwards-compatible entry point for the Teacup database suite.
        """
        self.install(analysis_type='teacup')

    def sipprverse_method(self):
        """
        Backwards-compatible entry point for the Teacup database suite.
        """
        self.install(analysis_type='teacup')

    def rmlst_method(self):
        """
        Run only the rMLST download.
        """
        self._run_method_if_needed(self.rmlst, 'rMLST', self.credentials)

    def sipprverse_targets(
        self,
        database_path,
        database_name='sipprverse_targets',
        download_id='18130808'
    ):
        """
        Download OLC-specific sipprverse targets.
        """
        self.custom_databases(
            database_path=database_path,
            database_name=database_name,
            download_id=download_id,
            compression='tar.gz',
            complete=True,
            excluded_paths=('genesippr',),
        )

    def sixteens_refseq_targets(self, database_path: str) -> None:
        """Install the updated RefSeq 16S references beside the legacy set."""
        accessions, renamed_headers = self._read_sixteens_sources()
        source_manifest = self._sixteens_source_manifest()
        marker_path = os.path.join(
            database_path, '.sixteens_refseq.complete'
        )
        if os.path.isfile(marker_path):
            os.remove(marker_path)

        staging_path = tempfile.mkdtemp(
            prefix='.sixteens_refseq.',
            dir=database_path,
        )
        staged_reference_path = os.path.join(
            staging_path, 'sixteens_full'
        )
        bait_path = os.path.join(
            staged_reference_path, 'bait', 'bacterial_filtered.fa'
        )
        genera_path = os.path.join(staged_reference_path, 'genera')
        os.makedirs(os.path.dirname(bait_path), exist_ok=True)

        try:
            total_batches = (
                len(accessions) + SIXTEENS_FETCH_BATCH_SIZE - 1
            ) // SIXTEENS_FETCH_BATCH_SIZE
            with open(bait_path, 'w', encoding='utf-8') as bait_fasta:
                for batch_number, start in enumerate(
                    range(0, len(accessions), SIXTEENS_FETCH_BATCH_SIZE),
                    start=1,
                ):
                    if batch_number > 1:
                        time.sleep(SIXTEENS_FETCH_INTERVAL_SECONDS)
                    batch = accessions[
                        start:start + SIXTEENS_FETCH_BATCH_SIZE
                    ]
                    logger.info(
                        'Fetching 16S RefSeq records, batch %s of %s',
                        batch_number,
                        total_batches,
                    )
                    request_data = urllib.parse.urlencode({
                        'db': 'nuccore',
                        'id': ','.join(batch),
                        'rettype': 'fasta',
                        'retmode': 'text',
                    }).encode('ascii')
                    request = urllib.request.Request(
                        SIXTEENS_EFETCH_URL,
                        data=request_data,
                        headers={
                            'Content-Type': (
                                'application/x-www-form-urlencoded'
                            ),
                            'User-Agent': 'OLCTools database setup',
                        },
                    )
                    with urllib.request.urlopen(
                        request,
                        context=self.context,
                        timeout=300,
                    ) as response:
                        fasta_text = response.read().decode('utf-8')

                    records = list(self._parse_fasta_records(fasta_text))
                    returned_accessions = [
                        header.split(maxsplit=1)[0]
                        for header, _ in records
                    ]
                    if (
                        len(returned_accessions) != len(batch)
                        or set(returned_accessions) != set(batch)
                    ):
                        missing = sorted(
                            set(batch) - set(returned_accessions)
                        )
                        unexpected = sorted(
                            set(returned_accessions) - set(batch)
                        )
                        raise RuntimeError(
                            'NCBI efetch returned a different accession set '
                            f'for batch {batch_number}; missing: '
                            f'{missing[:5]}, unexpected: {unexpected[:5]}.'
                        )

                    for header, sequence in records:
                        accession = header.split(maxsplit=1)[0]
                        renamed_header = renamed_headers[accession]
                        genus = renamed_header.split('|', 1)[1].split(
                            maxsplit=1
                        )[0]
                        if (
                            not genus
                            or genus in {'.', '..'}
                            or '/' in genus
                            or '\\' in genus
                            or any(ord(character) < 32 for character in genus)
                        ):
                            raise ValueError(
                                f'Unsafe genus label in 16S header: {genus!r}'
                            )
                        if not sequence:
                            raise RuntimeError(
                                f'NCBI efetch returned an empty sequence '
                                f'for {accession}.'
                            )

                        self._write_fasta_record(
                            fasta=bait_fasta,
                            header=renamed_header,
                            sequence=sequence,
                        )
                        genus_directory = os.path.join(genera_path, genus)
                        os.makedirs(genus_directory, exist_ok=True)
                        genus_fasta_path = os.path.join(
                            genus_directory, f'{genus}.fa'
                        )
                        with open(
                            genus_fasta_path, 'a', encoding='utf-8'
                        ) as genus_fasta:
                            self._write_fasta_record(
                                fasta=genus_fasta,
                                header=renamed_header,
                                sequence=sequence,
                            )

            if not self._is_fasta_with_sequence(path=bait_path):
                raise RuntimeError(
                    'NCBI efetch did not produce a valid 16S FASTA.'
                )
            genus_fastas = glob(os.path.join(genera_path, '*', '*.fa'))
            if not genus_fastas or any(
                not self._is_fasta_with_sequence(path=fasta)
                for fasta in genus_fastas
            ):
                raise RuntimeError(
                    'One or more genus-specific 16S FASTAs are missing or '
                    'invalid.'
                )

            kma_prefix = os.path.join(
                staged_reference_path, 'kma', 'sixteens'
            )
            os.makedirs(os.path.dirname(kma_prefix), exist_ok=True)
            kma_command = shlex.join([
                'kma', 'index', '-i', bait_path, '-o', kma_prefix
            ])
            run_subprocess(command=kma_command, check=True)
            if not DatabaseSetup._has_kma_index(kma_prefix):
                raise RuntimeError(
                    'KMA did not create a complete updated 16S index at '
                    f'{kma_prefix}.'
                )

            output_path = os.path.join(
                database_path, SIXTEENS_REFSEQ_DIRECTORY
            )
            if os.path.isdir(output_path):
                shutil.rmtree(output_path)
            elif os.path.exists(output_path):
                os.remove(output_path)
            os.replace(staging_path, output_path)
            staging_path = ''

            marker_temporary_path = marker_path + '.download'
            try:
                with open(
                    marker_temporary_path, 'w', encoding='utf-8'
                ) as marker:
                    json.dump(
                        {
                            'sources': source_manifest,
                            'accessions': len(accessions),
                            'genera': len(genus_fastas),
                        },
                        marker,
                        sort_keys=True,
                    )
                    marker.write('\n')
                os.replace(marker_temporary_path, marker_path)
            finally:
                if os.path.exists(marker_temporary_path):
                    os.remove(marker_temporary_path)
        finally:
            if staging_path and os.path.isdir(staging_path):
                shutil.rmtree(staging_path)

    @staticmethod
    def _parse_fasta_records(fasta_text: str):
        """Yield FASTA header and sequence pairs from one efetch response."""
        header = None
        sequence_parts = []
        for line in fasta_text.splitlines():
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                if header is not None:
                    yield header, ''.join(sequence_parts)
                header = line[1:].strip()
                if not header:
                    raise ValueError('NCBI efetch returned an empty header.')
                sequence_parts = []
            elif header is None:
                raise ValueError(
                    'NCBI efetch returned sequence data before a FASTA '
                    'header.'
                )
            else:
                sequence_parts.append(line)
        if header is not None:
            yield header, ''.join(sequence_parts)

    @staticmethod
    def _write_fasta_record(*, fasta, header: str, sequence: str) -> None:
        fasta.write(f'>{header}\n')
        for start in range(0, len(sequence), 80):
            fasta.write(f'{sequence[start:start + 80]}\n')

    @staticmethod
    def _read_sixteens_sources():
        """Load and validate the bundled accession and header-map files."""
        with open(
            SIXTEENS_SEQUENCE_FILE, encoding='utf-8'
        ) as sequence_file:
            accessions = [
                line.strip()
                for line in sequence_file
                if line.strip()
            ]
        if not accessions or len(accessions) != len(set(accessions)):
            raise ValueError(
                'The bundled 16S accession list is empty or contains '
                'duplicates.'
            )

        renamed_headers = {}
        with open(
            SIXTEENS_RENAMING_FILE,
            encoding='utf-8',
            newline='',
        ) as renaming_file:
            for line_number, row in enumerate(
                csv.reader(renaming_file, delimiter='\t'),
                start=1,
            ):
                if len(row) != 2:
                    raise ValueError(
                        'The bundled 16S renaming file must contain two '
                        f'tab-separated columns; invalid row {line_number}.'
                    )
                original_header, renamed_header = (
                    value.strip() for value in row
                )
                original_accession = original_header.split(
                    maxsplit=1
                )[0]
                renamed_accession, separator, renamed_description = (
                    renamed_header.partition('|')
                )
                if (
                    not original_accession
                    or not separator
                    or not renamed_description
                    or original_accession != renamed_accession
                    or original_accession in renamed_headers
                ):
                    raise ValueError(
                        'The bundled 16S renaming file contains an invalid '
                        f'or duplicate mapping on row {line_number}.'
                    )
                renamed_headers[original_accession] = renamed_header

        if set(accessions) != set(renamed_headers):
            missing = sorted(set(accessions) - set(renamed_headers))
            unexpected = sorted(set(renamed_headers) - set(accessions))
            raise ValueError(
                'The bundled 16S accession and renaming files do not match; '
                f'missing mappings: {missing[:5]}, '
                f'unexpected mappings: {unexpected[:5]}.'
            )
        return accessions, renamed_headers

    @staticmethod
    def _sixteens_source_manifest():
        """Return checksums for the bundled 16S input files."""
        manifest = {}
        for name, path in (
            ('sequence', SIXTEENS_SEQUENCE_FILE),
            ('renaming', SIXTEENS_RENAMING_FILE),
        ):
            digest = hashlib.sha256()
            with open(path, 'rb') as source:
                for chunk in iter(lambda: source.read(1024 * 1024), b''):
                    digest.update(chunk)
            manifest[name] = digest.hexdigest()
        return manifest

    def confindr_targets(
        self,
        database_path: str,
        database_name: str = 'ConFindr',
    ):
        """
        Download OLC-specific ConFindr targets.

        Args:
            database_name (str): Name of the database directory to store
            ConFindr targets.
        """
        logger.info('Downloading ConFindr databases.')

        # Path to the secret file containing credentials
        output_path = os.path.join(database_path, database_name)
        os.makedirs(output_path, exist_ok=True)

        targets_complete = all(
            self._is_valid_fasta(
                path=os.path.join(
                    output_path, f'{genus}_db_cgderived.fasta'
                )
            )
            for genus in ('Escherichia', 'Salmonella', 'Listeria')
        )
        if self.overwrite or not targets_complete:
            try:
                from confindr_src.methods import (
                    download_cgmlst_derived_data,
                )
            except ImportError as error:
                raise RuntimeError(
                    'ConFindr is required to install its genus databases.'
                ) from error
            download_cgmlst_derived_data(output_folder=output_path)
            targets_complete = all(
                self._is_valid_fasta(
                    path=os.path.join(
                        output_path, f'{genus}_db_cgderived.fasta'
                    )
                )
                for genus in ('Escherichia', 'Salmonella', 'Listeria')
            )
            if not targets_complete:
                raise RuntimeError(
                    'ConFindr did not produce valid genus-specific FASTAs.'
                )

        sketch_path = os.path.join(output_path, 'refseq.msh')
        if self._is_nonempty_file(sketch_path):
            return

        temporary_path = sketch_path + '.download'
        try:
            with urllib.request.urlopen(
                CONFINDR_MASH_SKETCH_URL,
                context=self.context,
                timeout=60,
            ) as response, open(temporary_path, 'wb') as output_file:
                shutil.copyfileobj(response, output_file)
            if not self._is_nonempty_file(temporary_path):
                raise RuntimeError(
                    'The ConFindr Mash sketch download was empty.'
                )
            os.replace(temporary_path, sketch_path)
        finally:
            if os.path.exists(temporary_path):
                os.remove(temporary_path)

    @staticmethod
    def mlst(
        databasepath: str,
        genera: tuple = (
            'Escherichia', 'Salmonella', 'Yersinia', 'Campylobacter',
            'Cronobacter', 'Listeria', 'Bacillus', 'Staphylococcus', 'Vibrio'
        )
    ) -> None:
        """
        Download the up-to-date MLST profiles and alleles from PubMLST.

        Args:
            databasepath (str): Path to the directory to store MLST databases.
            genera (tuple): Tuple of genera to for which MLST profiles and
                alleles will be downloaded
        """
        logger.info('Downloading MLST databases from PubMLST')

        # Iterate through each genus in the provided genera tuple
        for genus in genera:
            args = CustomBox()
            args.genus = genus
            args.repository_url = 'http://pubmlst.org/data/dbases.xml'
            args.force_scheme_name = False
            args.path = os.path.join(databasepath, 'MLST', genus)

            # Path to the file indicating the download is complete
            complete_file = os.path.join(args.path, 'complete')

            has_data = DatabaseSetup._directory_has_nonempty_files(
                args.path,
                ignored_files=('complete',),
            )
            if not os.path.isfile(complete_file) or not has_data:
                if os.path.isfile(complete_file):
                    os.remove(complete_file)
                # Download the MLST profiles and alleles for the genus
                get_mlst.main(args)

                downloaded_files = [
                    path
                    for path in glob(os.path.join(args.path, '*'))
                    if DatabaseSetup._is_nonempty_file(path)
                ]
                if not downloaded_files:
                    raise RuntimeError(
                        f'MLST setup produced no files for {genus}.'
                    )

                # Create the complete file and write the list of downloaded
                # files
                with open(complete_file, 'w', encoding='utf-8') as complete:
                    complete.write('\n'.join(downloaded_files))

    def enterobase_mlst(
        self,
        databasepath,
        genera=(
            'Escherichia',
            'Salmonella',
            'Yersinia'
        )
    ):
        """
        Download the necessary up-to-date MLST profiles and alleles from
        Enterobase.
        """
        logger.info('Downloading MLST databases from Enterobase')
        for genus in genera:
            self.enterobase_download(
                'MLST_Achtman', databasepath, 'MLST', genus)

    def enterobase_download(
            self,
            scheme: str,
            databasepath: str,
            analysis: str,
            genus: str) -> None:
        """
        Download the appropriate scheme (MLST_Achtman/cgMLST) for the
        requested genus.

        Args:
            scheme (str): The scheme to download (e.g., MLST_Achtman, cgMLST).
            databasepath (str): Path to the directory to store the downloaded
                scheme.
            analysis (str): Type of analysis (e.g., MLST, cgMLST).
            genus (str): Genus for which the scheme is to be downloaded.
        """
        # Get the genus name as recognized by EnteroBase
        enterobase_genus = self.genus_dict[genus]

        # Construct the EnteroBase API download command
        enterobase_cmd = (
            f'python -m olctools.database_setup.enterobase_api_download -o '
            f'{enterobase_genus} -s {scheme} -d {databasepath}'
        )

        # Check if the directory for the analysis and genus exists
        if not os.path.isdir(os.path.join(databasepath, analysis, genus)):
            # Run the EnteroBase API download command
            out, err = run_subprocess(enterobase_cmd)
            print(out, err)

    @staticmethod
    def rmlst(databasepath: str, credentials: str) -> None:
        """
        Get the most up-to-date profiles and alleles from PubMLST.

        Args:
            databasepath (str): Path to the directory to store rMLST databases.
            credentials (str): Path to the credentials file for PubMLST access.
        """
        logger.info('Downloading rMLST database')

        # Path to the file indicating the download is complete
        complete_file = os.path.join(databasepath, 'rMLST', 'complete')

        # Only download if the complete file does not exist
        if not os.path.isfile(complete_file):
            args = CustomBox()
            args.path = databasepath
            args.logging = 'INFO'
            args.credentials = credentials

            # Download the rMLST profiles and alleles
            from olctools.database_setup import get_rmlst

            rmlst_object = get_rmlst.Get(args)
            rmlst_object.get_rmlst_helper()

            profile_path = os.path.join(databasepath, 'rMLST', 'profile.txt')
            if (
                not os.path.isfile(profile_path)
                or os.path.getsize(profile_path) <= 100
            ):
                raise RuntimeError(
                    'The PubMLST rMLST profile was not downloaded correctly.'
                )

            # Create the complete file and write the list of downloaded files
            with open(complete_file, 'w', encoding='utf-8') as complete:
                complete.write(
                    '\n'.join(
                        glob(
                            os.path.join(databasepath, 'rMLST', '*')
                        )
                    )
                )

        # Current COWBAT consumers use a lowercase directory on Linux.
        uppercase_path = os.path.join(databasepath, 'rMLST')
        lowercase_path = os.path.join(databasepath, 'rmlst')
        if os.path.isdir(uppercase_path):
            shutil.copytree(
                uppercase_path,
                lowercase_path,
                dirs_exist_ok=True,
            )
        combined_fasta = os.path.join(
            lowercase_path, 'rMLST_combined.fasta'
        )
        if not DatabaseSetup._is_valid_fasta(path=combined_fasta):
            raise RuntimeError(
                f'The combined rMLST FASTA is missing or invalid: '
                f'{combined_fasta}'
            )

        kma_prefix = os.path.join(lowercase_path, 'rmlst')
        command = (
            f'kma index -i {shlex.quote(combined_fasta)} '
            f'-o {shlex.quote(kma_prefix)} -ME'
        )
        run_subprocess(command, check=True)
        if not DatabaseSetup._has_kma_index(kma_prefix):
            raise RuntimeError(
                f'KMA did not create a complete rMLST index at {kma_prefix}.'
            )

    def enterobase_cgmlst(
        self,
        databasepath,
        genera=(
            'Escherichia',
            'Yersinia'
        )
    ):
        """
        Download the necessary up-to-date cgMLST profiles and alleles from
        Enterobase.
        """
        logger.info('Downloading cMLST databases from Enterobase')
        for genus in genera:
            self.enterobase_download('cgMLST', databasepath, 'cgMLST', genus)

    def mash(self, database_path: str) -> None:
        """Install the verified RefSeq bacterial v237 Mash reference.

        Args:
            databasepath (str): Path to the directory to store MASH sketches.
        """
        logger.info('Setting up the RefSeq bacterial v237 MASH database')

        database_path = self.create_database_folder(database_path, 'mash')
        sketch_path = os.path.join(
            database_path, 'RefSeqSketchesDefaults.msh'
        )
        report_path = os.path.join(database_path, 'assembly_report.txt')

        for output_path, source_url, checksum in (
            (
                sketch_path,
                FRDR_MASH_DATABASE_URL,
                FRDR_MASH_DATABASE_SHA256,
            ),
            (
                report_path,
                FRDR_MASH_REPORT_URL,
                FRDR_MASH_REPORT_SHA256,
            ),
        ):
            checksum_path = f'{output_path}.sha256'
            try:
                with open(checksum_path, encoding='utf-8') as checksum_file:
                    installed_checksum = checksum_file.read().strip()
            except OSError:
                installed_checksum = ''
            if (
                self.overwrite
                or not self._is_nonempty_file(output_path)
                or installed_checksum != checksum
            ):
                logger.info('Downloading verified Mash reference file %s',
                            os.path.basename(output_path))
                self._download_verified_file(
                    target_url=source_url,
                    output_file=output_path,
                    expected_sha256=checksum,
                )
                self._write_checksum_marker(
                    marker_path=checksum_path,
                    checksum=checksum,
                )

        summary_path = os.path.join(
            database_path, 'assembly_summary_refseq.txt'
        )
        summary_checksum_path = f'{summary_path}.source.sha256'
        try:
            with open(
                summary_checksum_path, encoding='utf-8'
            ) as checksum_file:
                converted_checksum = checksum_file.read().strip()
        except OSError:
            converted_checksum = ''
        if (
            self.overwrite
            or not self._is_nonempty_file(summary_path)
            or converted_checksum != FRDR_MASH_REPORT_SHA256
        ):
            self._convert_mash_assembly_report(
                source_path=report_path,
                output_path=summary_path,
            )
            self._write_checksum_marker(
                marker_path=summary_checksum_path,
                checksum=FRDR_MASH_REPORT_SHA256,
            )

    def _download_verified_file(
        self,
        *,
        target_url: str,
        output_file: str,
        expected_sha256: str,
    ) -> None:
        """Stream a download to a temporary file and verify its SHA-256."""
        temporary_path = f'{output_file}.download'
        digest = hashlib.sha256()
        try:
            with urllib.request.urlopen(
                target_url,
                context=self.context,
                timeout=300,
            ) as response, open(temporary_path, 'wb') as output:
                while True:
                    chunk = response.read(1024 * 1024)
                    if not chunk:
                        break
                    digest.update(chunk)
                    output.write(chunk)

            actual_sha256 = digest.hexdigest()
            if actual_sha256 != expected_sha256:
                raise RuntimeError(
                    f'SHA-256 verification failed for {target_url}: '
                    f'expected {expected_sha256}, received {actual_sha256}.'
                )
            os.replace(temporary_path, output_file)
        finally:
            if os.path.exists(temporary_path):
                os.remove(temporary_path)

    @staticmethod
    def _write_checksum_marker(*, marker_path: str, checksum: str) -> None:
        """Atomically record the checksum of a verified installed file."""
        temporary_path = f'{marker_path}.download'
        try:
            with open(temporary_path, 'w', encoding='utf-8') as marker:
                marker.write(f'{checksum}\n')
            os.replace(temporary_path, marker_path)
        finally:
            if os.path.exists(temporary_path):
                os.remove(temporary_path)

    @staticmethod
    def _convert_mash_assembly_report(
        *,
        source_path: str,
        output_path: str,
    ) -> None:
        """Convert FRDR's assembly report to Mash's legacy lookup format."""
        temporary_path = f'{output_path}.download'
        required_columns = {'Assembly_Accession', 'Organism_Name'}
        record_count = 0
        try:
            with open(
                source_path, 'r', encoding='utf-8', newline=''
            ) as source, open(
                temporary_path, 'w', encoding='utf-8', newline=''
            ) as output:
                reader = csv.DictReader(source, delimiter='\t')
                if not reader.fieldnames or not required_columns.issubset(
                    reader.fieldnames
                ):
                    raise ValueError(
                        'FRDR Mash assembly report is missing required '
                        'columns: Assembly_Accession and Organism_Name.'
                    )

                output.write(
                    '#assembly_accession\tbioproject\tbiosample\twgs_master'
                    '\trefseq_category\ttaxid\tspecies_taxid\torganism_name\n'
                )
                for row in reader:
                    accession = (row.get('Assembly_Accession') or '').strip()
                    organism_name = (
                        row.get('Organism_Name') or ''
                    ).strip()
                    if not accession or not organism_name:
                        raise ValueError(
                            'FRDR Mash assembly report contains a record '
                            'without an accession or organism name.'
                        )

                    if organism_name.startswith('['):
                        closing_bracket = organism_name.find(']')
                        if closing_bracket > 1:
                            organism_name = (
                                organism_name[1:closing_bracket] + ' '
                                + organism_name[closing_bracket + 1:]
                            ).strip()
                    organism_name = ' '.join(organism_name.split())
                    if len(organism_name.split()) == 1:
                        organism_name = f'{organism_name} sp.'

                    values = (
                        accession,
                        'na',
                        'na',
                        'na',
                        'na',
                        'na',
                        'na',
                        organism_name,
                    )
                    output.write(
                        '\t'.join(
                            value.replace(',', ';')
                            .replace('\t', ' ')
                            .replace('\r', ' ')
                            .replace('\n', ' ')
                            for value in values
                        )
                        + '\n'
                    )
                    record_count += 1

            if record_count == 0:
                raise ValueError(
                    'FRDR Mash assembly report contains no genome records.'
                )
            os.replace(temporary_path, output_path)
        finally:
            if os.path.exists(temporary_path):
                os.remove(temporary_path)

    @staticmethod
    def url_request(target_url: str, output_file: str, context: Any) -> None:
        """
        Use urllib to download the requested file from the target URL.

        Args:
            target_url (str): URL of the file to download.
            output_file (str): Path to save the downloaded file.
            context (Any): SSL context for secure connections.
        """
        # Open the URL and download the file in chunks
        request = urllib.request.urlopen(target_url, context=context)
        with open(output_file, 'wb') as targets:
            while True:
                data = request.read(4096)
                if not data:
                    break
                targets.write(data)

    def custom_databases(
        self,
        database_path: str,
        database_name: str,
        download_id: str,
        f_type: str = 'files',
        post_id: Optional[str] = None,
        compression: str = 'tar',
        nested: bool = False,
        complete: bool = False,
        excluded_paths: tuple[str, ...] = (),
    ) -> None:
        """
        Download and extract a .tar.gz file from figshare.

        Args:
            database_path (str): Path to the directory to store the database.
            database_name (str): Name of the database.
            download_id (str): Figshare download ID.
            f_type (str): Type of figshare file (default is 'files').
            post_id (Optional[str]): Post ID for figshare (default is None).
            compression (str): Compression type (default is 'tar').
            nested (bool): Whether the database is nested (default is False).
            complete (bool): Whether to create a 'complete' file after
                extraction (default is False).
            excluded_paths: Top-level archive directories not needed by the suite.
        """
        logger.info('Downloading %s databases', database_name)

        # Adjust the database path if nested
        if nested:
            database_path = os.path.join(database_path, database_name)

        # Keep separate completion markers because both archives extract into
        # the shared database root.
        complete_file = os.path.join(
            database_path,
            f'.{database_name}.complete',
        )

        if os.path.isfile(complete_file) and not self.overwrite:
            logger.info('%s database archive is already installed', database_name)
            return
        if os.path.isfile(complete_file):
            os.remove(complete_file)

        # Create the database directory if it doesn't exist
        os.makedirs(database_path, exist_ok=True)

        # Path to the downloaded tar file
        tar_file = os.path.join(
            database_path,
            f'.{database_name}.{download_id}.archive',
        )

        # Construct the target URL for downloading the file
        target_url = f'https://ndownloader.figshare.com/{f_type}/{download_id}'
        if post_id:
            target_url += f'/{post_id}'
        logger.debug('%s', target_url)

        # Download the file if the 'complete' file doesn't exist
        if not os.path.isfile(complete_file):
            self.url_request(target_url, tar_file, self.context)

        # Decompress the downloaded file
        self.decompress(
            database_path=database_path,
            database_name=database_name,
            compression=compression,
            compressed_file=tar_file,
            excluded_paths=excluded_paths,
        )

        # Create the 'complete' file if specified
        if complete:
            with open(complete_file, 'w', encoding='utf-8') as marker_file:
                marker_file.write('')

    @staticmethod
    def decompress(
        database_path: str,
        database_name: str,
        compression: str,
        compressed_file: str,
        excluded_paths: tuple[str, ...] = (),
    ) -> None:
        """
        Decompress the provided file using the appropriate library.

        Args:
            database_path (str): Path to the directory to store the
                decompressed files.
            database_name (str): Name of the database.
            compression (str): Compression type ('tar', 'gz', or 'zip').
            compressed_file (str): Path to the compressed file.
        """
        # Guard statement to check if the compressed file exists
        if not os.path.isfile(compressed_file):
            logger.warning(
                'Compressed file %s does not exist', compressed_file
            )
            raise FileNotFoundError

        # Decompress based on the specified compression type
        if compression in {'tar', 'tar.gz', 'tgz'}:
            logger.info('Extracting %s from archives', database_name)
            with tarfile.open(compressed_file, 'r:*') as tar:
                _safe_extract_tar(
                    tar=tar,
                    database_path=database_path,
                    excluded_paths=excluded_paths,
                )
        elif compression == 'gz':
            logger.info('Extracting %s from archives', database_name)
            with gzip.open(compressed_file, 'rb') as gz:
                file_name = os.path.basename(
                    os.path.splitext(compressed_file)[0]
                )

                # Create the output directory if required
                specific_database_path = os.path.join(
                    database_path,
                    database_name
                )

                os.makedirs(specific_database_path, exist_ok=True)
                output_file = os.path.join(
                    specific_database_path, file_name
                )

                # Write the decompressed output to the file
                with open(output_file, 'wb') as output:
                    shutil.copyfileobj(gz, output)

        elif compression == 'zip':
            logger.info('Extracting %s from archives', database_name)
            with zipfile.ZipFile(compressed_file, 'r') as zip_file:
                zip_file.extractall(path=database_path)
        else:
            logger.error('Unsupported compression type: %s', compression)
            return

        # Remove the compressed file after extraction
        os.remove(compressed_file)

    def cge_db_downloader(
        self,
        database_path: str,
        analysistype: str,
        dbname: str,
        extension_in: str = 'fsa',
        extension_out: str = 'tfa'
    ) -> None:
        """
        Clones CGE databases into appropriate folder.

        Args:
            database_path (str): Path to the directory to store the database.
            analysistype (str): Type of analysis (e.g., serosippr).
            dbname (str): Name of the database to clone.
            extension_in (str): Input file extension (default is 'fsa').
            extension_out (str): Output file extension (default is 'tfa').
        """
        logger.info('Downloading %s database', analysistype)

        # Adjust the database path based on the analysis type
        if analysistype == 'serosippr':
            database_path = os.path.join(
                database_path, analysistype, 'Escherichia')
        else:
            database_path = os.path.join(database_path, analysistype)

        # Construct the git clone command
        target_call = (
            f'GIT_TERMINAL_PROMPT=0 '
            f'git -c http.sslVerify=false clone '
            f'https://bitbucket.org/genomicepidemiology/'
            f'{dbname}.git {database_path}'
        )

        # Clone the database repository
        self.database_clone(target_call, database_path)

        # Rename files if the input and output extensions differ
        if extension_in != extension_out:
            fasta_files = glob(
                os.path.join(database_path, f'*.{extension_in}')
            )
            for fasta in fasta_files:
                filename = os.path.splitext(fasta)[0]
                os.rename(fasta, f'{filename}.{extension_out}')

        # Combine target files when the existing output is missing or invalid
        combined_file = os.path.join(database_path, 'combinedtargets.fasta')
        if not self._is_valid_fasta(path=combined_file):
            if os.path.exists(combined_file):
                os.remove(combined_file)
            database_files = glob(
                os.path.join(
                    database_path,
                    f'*.{extension_out}'))
            if not database_files:
                raise RuntimeError(
                    f'No {extension_out} targets found in {database_path}.'
                )
            combinetargets(database_files, database_path)
            if not self._is_valid_fasta(path=combined_file):
                raise RuntimeError(
                    f'Combined targets are missing or invalid: {combined_file}'
                )

    @staticmethod
    def create_database_folder(databasepath: str, database: str) -> str:
        """
        Create an appropriately named folder in which the database is to be
        stored.

        Args:
            databasepath (str): Path to the parent directory for the database.
            database (str): Name of the database.

        Returns:
            str: Path to the created database folder.
        """
        logger.info('Setting up %s database', database)

        # Construct the full path to the database folder
        database_folder_path = os.path.join(databasepath, database)

        # Guard statement to check if the path is valid
        if not database_folder_path:
            logger.error(
                'Invalid database folder path: %s', database_folder_path
            )
            return ''

        # Create the database folder if it doesn't exist
        os.makedirs(database_folder_path, exist_ok=True)

        return database_folder_path

    def database_download(
        self,
        output_file: str,
        target_url: str,
        database_path: str,
        complete: bool = False
    ) -> None:
        """
        Check to see if the download has previously been completed.

        Args:
            output_file (str): Path to save the downloaded file.
            target_url (str): URL of the file to download.
            database_path (str): Path to the directory to store the database.
            complete (bool): Whether to create a 'complete' file after download
        """
        # Keep completion state specific to this downloaded file.
        complete_file = f'{output_file}.complete'

        # Download missing or empty files even if an old marker exists.
        if not self._is_nonempty_file(output_file):
            if os.path.exists(output_file):
                os.remove(output_file)
            if os.path.isfile(complete_file):
                os.remove(complete_file)
            # Download the file from the target URL
            self.url_request(target_url, output_file, self.context)

            if not self._is_nonempty_file(output_file):
                raise RuntimeError(
                    f'Download did not produce a non-empty file: {output_file}'
                )

            # Create the 'complete' file if specified
            if complete:
                with open(complete_file, 'w', encoding='utf-8') as complete_f:
                    complete_f.write('')

    @staticmethod
    def database_clone(
        target_call: str,
        database_path: str,
        complete: bool = False
    ) -> None:
        """
        Checks to see if the database has already been downloaded.

        Args:
            target_call (str): Command to clone the database repository.
            database_path (str): Path to the directory to store the database.
            complete (bool): Whether to create a 'complete' file after cloning
        """
        # Path to the 'complete' file indicating clone completion
        complete_file = os.path.join(database_path, 'complete')
        clone_exists = os.path.isfile(
            os.path.join(database_path, '.git', 'HEAD')
        )

        # Resume post-clone processing when the Git checkout already exists.
        if not os.path.isfile(complete_file) and not clone_exists:
            logger.info('Cloning database into %s', database_path)
            try:
                out, err = run_subprocess(target_call, check=True)
            except RuntimeError as error:
                logger.error(
                    'Database clone failed for %s: %s',
                    database_path,
                    error,
                )
                raise

            if out.strip():
                logger.info('Clone output: %s', out.strip())
            if err.strip():
                logger.info('Clone messages: %s', err.strip())
            logger.info('Database clone completed in %s', database_path)

            # Create the 'complete' file if specified
            if complete:
                with open(complete_file, 'w', encoding='utf-8') as complete_f:
                    complete_f.write(out)
                    complete_f.write(err)

    def download_date(self):
        """
        Write the current date to file.
        """

        # Set the date file
        date_file = os.path.join(self.database_path, 'download_date')

        with open(date_file, 'w', encoding='utf-8') as download:
            download.write(f'{datetime.today():%Y-%m-%d}')

    def _mlst_wrapper(self, databasepath: str) -> None:
        """
        Wrapper for MLST download to handle Enterobase option.

        Args:
            databasepath (str): Path to the directory to store MLST databases.
        """
        # Check if Enterobase option is enabled
        if self.enterobase:
            # Download MLST databases using Enterobase
            self.enterobase_mlst(databasepath)
            # Download MLST databases from PubMLST
            self.mlst(databasepath)
        else:
            # Download MLST databases from PubMLST
            self.mlst(databasepath)

    def _cge_db_downloader_wrapper(
            self,
            databasepath: str,
            analysistype: str) -> None:
        """
        Wrapper for CGE database downloader to handle different analysis types.

        Args:
            databasepath (str): Path to the directory to store CGE databases.
            analysistype (str): Type of analysis (e.g., serosippr).
        """
        # VirulenceFinder uses a distinct repository name on Bitbucket.
        dbname = (
            'virulencefinder_db'
            if analysistype == 'virulence'
            else f'{analysistype}_db'
        )

        # Download the CGE database for the specified analysis type
        self.cge_db_downloader(databasepath, analysistype, dbname)


def _safe_extract_tar(
    *,
    tar: tarfile.TarFile,
    database_path: str,
    excluded_paths: tuple[str, ...] = (),
) -> None:
    """Extract reference bundles without permitting path traversal."""
    root = os.path.realpath(database_path)
    selected_members = []
    for member in tar.getmembers():
        destination = os.path.realpath(os.path.join(root, member.name))
        if os.path.commonpath((root, destination)) != root:
            raise ValueError(
                f'Archive member escapes the database directory: {member.name}'
            )
        if member.issym() or member.islnk():
            raise ValueError(
                f'Archive links are not supported: {member.name}'
            )
        archive_root = member.name.removeprefix('./').split('/', 1)[0]
        if archive_root not in excluded_paths:
            selected_members.append(member)
    if hasattr(tarfile, 'data_filter'):
        tar.extractall(path=root, members=selected_members, filter='data')
    else:
        tar.extractall(path=root, members=selected_members)


# If the script is called from the command line, then call the argument parser
if __name__ == '__main__':
    parser = ArgumentParser(
        description='Downloads and sets up required databases'
    )
    parser.add_argument(
        '-d', '--database_path',
        required=True,
        help='Parent directory for the suite-specific, date-versioned '
        'database folder.'
    )
    parser.add_argument(
        '-c', '--credentials',
        help='Name and path of folder containing required rMLST credentials.'
    )
    parser.add_argument(
        '-a', '--analysis-type',
        choices=('teacup', 'cowbat'),
        required=True,
        help='Database suite to install.'
    )
    parser.add_argument(
        '--geneseekr-source',
        help='Use a local GeneSeekr genus-target tree instead of Figshare.'
    )
    parser.add_argument(
        '--ca-bundle',
        default=DEFAULT_CA_BUNDLE,
        help='CA bundle used to verify Bakta database downloads '
        f'(default: {DEFAULT_CA_BUNDLE}).'
    )
    parser.add_argument(
        '-o', '--overwrite',
        action='store_true',
        help='Optionally allow for the overwriting of database files in '
        'the database path. Defaults to False, so if the output folder '
        'exists, that part of the download will be skipped.'
    )
    parser.add_argument(
        '-e', '--enterobase',
        action='store_true',
        help='Use Enterobase to download MLST definitions for Escherichia, '
        'Salmonella, and Yersinia, as well as cgMLST schemes for '
        'Escherichia and Yersinia. Disabled by default'
    )
    parser.add_argument(
        '-v', '--verbose',
        action='store_true',
        help='Option to include debug level logging messages.'
    )
    parser.add_argument(
        '--resfinder-only',
        action='store_true',
        help='Download only the ResFinder database (legacy utility mode).'
    )
    arguments = parser.parse_args()

    # Create a logger
    logger.setLevel(
        getattr(
            logging, 'INFO' if not arguments.verbose else 'DEBUG'
        )
    )

    # Create a formatter without milliseconds
    formatter = logging.Formatter(
        '%(asctime)s - %(levelname)s - %(message)s',
        datefmt='%Y-%m-%d %H:%M:%S'
    )
    if not logger.handlers:
        handler = logging.StreamHandler()
        handler.setFormatter(formatter)
        logger.addHandler(handler)
    logger.propagate = False

    # Create an object
    pipeline = DatabaseSetup(
        database_path=arguments.database_path,
        credentials=arguments.credentials,
        overwrite=arguments.overwrite,
        enterobase=arguments.enterobase,
        ca_bundle=arguments.ca_bundle,
    )

    # Run the appropriate analyses
    if arguments.resfinder_only:
        pipeline.cge_db_downloader(
            database_path=pipeline.database_path,
            analysistype='resfinder',
            dbname='resfinder_db'
        )
        raise SystemExit

    pipeline.install(
        analysis_type=arguments.analysis_type,
        geneseekr_source=arguments.geneseekr_source,
    )
