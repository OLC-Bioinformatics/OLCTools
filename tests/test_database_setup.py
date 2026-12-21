"""Focused tests for suite-aware database installation."""

import hashlib
import io
import logging
import os
import shlex
import sys
import tarfile
import types
from datetime import datetime
from pathlib import Path
from unittest.mock import Mock

from urllib.parse import parse_qs

import pytest
from unittest.mock import patch

from olctools.database_setup.database_setup import (
    BAKTA_DB_AMRFINDER_REQUIRED_FILES,
    BAKTA_DB_IMAGE,
    BAKTA_DB_REQUIRED_FILES,
    DatabaseSetup,
)


def _setup(tmp_path, analysis_type='teacup'):
    credentials = tmp_path / 'credentials'
    credentials.mkdir()
    (credentials / 'secret.txt').write_text('key\nsecret\n', encoding='utf-8')
    setup = DatabaseSetup(
        database_path=str(tmp_path / 'databases'),
        credentials=str(credentials),
    )
    version = datetime.now().strftime('%y%m%d')
    target_dir = (
        tmp_path / 'databases' / f'{analysis_type}-{version}'
        / 'GeneSeekr' / 'Escherichia'
    )
    target_dir.mkdir(parents=True)
    (target_dir / 'marker.fasta').write_text('>marker\nACGT\n', encoding='utf-8')
    return setup


def test_install_teacup_installs_shared_databases(tmp_path):
    setup = _setup(tmp_path)
    os.makedirs(
        os.path.join(
            setup.database_root_path,
            f'teacup-{datetime.now():%y%m%d}',
            'mash',
        )
    )
    setup.sipprverse_targets = Mock()
    setup.shiga_toxin_targets = Mock()
    setup.confindr_targets = Mock()
    setup.rmlst = Mock()
    setup.bakta_database = Mock()
    setup.gtdbtk_database = Mock()
    setup.mash = Mock()
    setup._mlst_wrapper = Mock()
    setup._cge_db_downloader_wrapper = Mock()
    setup._validate_credentials = Mock()
    setup.sixteens_refseq_targets = Mock()

    setup.install('teacup')

    assert os.path.basename(setup.database_path) == (
        f'teacup-{datetime.now():%y%m%d}'
    )
    setup.sipprverse_targets.assert_called_once_with(setup.database_path)
    setup.sixteens_refseq_targets.assert_called_once_with(
        setup.database_path
    )
    setup.shiga_toxin_targets.assert_called_once_with(
        database_path=setup.database_path
    )
    setup.confindr_targets.assert_called_once_with(
        setup.database_path, 'ConFindr'
    )
    setup.rmlst.assert_called_once_with(setup.database_path, setup.credentials)
    setup.bakta_database.assert_called_once_with(
        setup.database_path, '/etc/ssl/certs/ca-certificates.crt'
    )
    setup.mash.assert_called_once_with(setup.database_path)
    setup._mlst_wrapper.assert_called_once_with(setup.database_path)
    setup._cge_db_downloader_wrapper.assert_not_called()
    setup.gtdbtk_database.assert_not_called()
    assert os.path.isfile(os.path.join(setup.database_path, 'download_date'))


def test_run_method_if_needed_retries_empty_rmlst_directory(tmp_path):
    setup = _setup(tmp_path)
    rmlst_path = tmp_path / 'databases' / 'rMLST'
    rmlst_path.mkdir()
    method = Mock()

    setup._run_method_if_needed(method, 'rMLST', setup.credentials)

    method.assert_called_once_with(setup.database_path, setup.credentials)


def test_run_method_if_needed_skips_valid_rmlst_database(tmp_path):
    setup = _setup(tmp_path)
    rmlst_path = tmp_path / 'databases' / 'rMLST'
    lower_path = rmlst_path.parent / 'rmlst'
    rmlst_path.mkdir()
    lower_path.mkdir()
    profile = 'profile\t' + ('x' * 110)
    (rmlst_path / 'profile.txt').write_text(profile, encoding='utf-8')
    (rmlst_path / 'complete').touch()
    (lower_path / 'profile.txt').write_text(profile, encoding='utf-8')
    for suffix in ('.name', '.length.b', '.seq.b', '.comp.b'):
        (lower_path / f'rmlst{suffix}').write_text('index', encoding='utf-8')
    method = Mock()

    setup._run_method_if_needed(method, 'rMLST', setup.credentials)

    method.assert_not_called()


def test_run_method_if_needed_retries_rmlst_without_kma_index(tmp_path):
    setup = _setup(tmp_path)
    rmlst_path = tmp_path / 'databases' / 'rMLST'
    lower_path = rmlst_path.parent / 'rmlst'
    rmlst_path.mkdir()
    lower_path.mkdir()
    profile = 'profile\t' + ('x' * 110)
    (rmlst_path / 'profile.txt').write_text(profile, encoding='utf-8')
    (rmlst_path / 'complete').touch()
    (lower_path / 'profile.txt').write_text(profile, encoding='utf-8')
    (rmlst_path / 'rMLST_combined.fasta').write_text(
        '>allele\n' + ('ACGT' * 40) + '\n',
        encoding='utf-8',
    )
    method = Mock()

    setup._run_method_if_needed(method, 'rMLST', setup.credentials)

    method.assert_called_once_with(setup.database_path, setup.credentials)
    assert (rmlst_path / 'complete').is_file()


def test_mash_installs_verified_v237_database_and_converts_metadata(
    tmp_path, monkeypatch
):
    setup = _setup(tmp_path)
    mash_path = (
        Path(setup.database_path) / 'mash'
    )
    mash_path.mkdir()
    sketch_path = mash_path / 'RefSeqSketchesDefaults.msh'
    sketch_path.write_bytes(b'old mash sketch')
    (mash_path / 'assembly_summary_refseq.txt').write_text(
        'old summary\n',
        encoding='utf-8',
    )

    sketch_content = b'new v237 mash sketch'
    report_content = (
        'Assembly_Accession\tOrganism_Name\n'
        'GCF_000008505.1\t[Bacillus thuringiensis] serovar konkukian\n'
        'GCF_000022305.1\t[Acidovorax] ebreus TPSY\n'
    ).encode()
    sketch_sha256 = hashlib.sha256(sketch_content).hexdigest()
    report_sha256 = hashlib.sha256(report_content).hexdigest()
    monkeypatch.setattr(
        'olctools.database_setup.database_setup.FRDR_MASH_DATABASE_URL',
        'https://example.org/RefSeq_bacteria_v237.msh',
    )
    monkeypatch.setattr(
        'olctools.database_setup.database_setup.FRDR_MASH_DATABASE_SHA256',
        sketch_sha256,
    )
    monkeypatch.setattr(
        'olctools.database_setup.database_setup.FRDR_MASH_REPORT_URL',
        'https://example.org/assembly_report.txt',
    )
    monkeypatch.setattr(
        'olctools.database_setup.database_setup.FRDR_MASH_REPORT_SHA256',
        report_sha256,
    )
    payloads = {
        'https://example.org/RefSeq_bacteria_v237.msh': sketch_content,
        'https://example.org/assembly_report.txt': report_content,
    }
    downloaded_urls = []

    def fake_urlopen(url, *, context, timeout):
        downloaded_urls.append(url)
        return io.BytesIO(payloads[url])

    monkeypatch.setattr(
        'olctools.database_setup.database_setup.urllib.request.urlopen',
        fake_urlopen,
    )

    setup.mash(setup.database_path)

    assert downloaded_urls == list(payloads)
    assert sketch_path.read_bytes() == sketch_content
    assert (mash_path / 'assembly_report.txt').read_bytes() == report_content
    summary_lines = (
        mash_path / 'assembly_summary_refseq.txt'
    ).read_text(encoding='utf-8').splitlines()
    assert summary_lines[0] == (
        '#assembly_accession\tbioproject\tbiosample\twgs_master'
        '\trefseq_category\ttaxid\tspecies_taxid\torganism_name'
    )
    assert summary_lines[1].split('\t')[0] == 'GCF_000008505.1'
    assert summary_lines[1].split('\t')[7] == (
        'Bacillus thuringiensis serovar konkukian'
    )
    assert summary_lines[2].split('\t')[7] == 'Acidovorax ebreus TPSY'
    assert (mash_path / 'RefSeqSketchesDefaults.msh.sha256').read_text(
        encoding='utf-8'
    ).strip() == sketch_sha256
    assert (
        mash_path / 'assembly_summary_refseq.txt.source.sha256'
    ).read_text(encoding='utf-8').strip() == report_sha256

    downloaded_urls.clear()
    setup.mash(setup.database_path)
    assert downloaded_urls == []

    setup.overwrite = True
    setup.mash(setup.database_path)
    assert downloaded_urls == list(payloads)


def test_verified_mash_download_preserves_existing_file_on_checksum_error(
    tmp_path, monkeypatch
):
    setup = _setup(tmp_path)
    output_path = tmp_path / 'existing.msh'
    output_path.write_bytes(b'previous valid file')
    monkeypatch.setattr(
        'olctools.database_setup.database_setup.urllib.request.urlopen',
        lambda *_args, **_kwargs: io.BytesIO(b'corrupt download'),
    )

    with pytest.raises(RuntimeError, match='SHA-256 verification failed'):
        setup._download_verified_file(
            target_url='https://example.org/reference.msh',
            output_file=str(output_path),
            expected_sha256=hashlib.sha256(b'expected').hexdigest(),
        )

    assert output_path.read_bytes() == b'previous valid file'
    assert not (tmp_path / 'existing.msh.download').exists()


def test_sixteens_refseq_targets_downloads_and_builds_compatible_layout(
    tmp_path, monkeypatch
):
    setup = _setup(tmp_path)
    sequence_file = tmp_path / 'sequence.txt'
    sequence_file.write_text(
        'NR_000001.1\nNR_000002.1\n',
        encoding='utf-8',
    )
    renaming_file = tmp_path / 'renaming.csv'
    renaming_file.write_text(
        'NR_000001.1 Bacillus subtilis 16S ribosomal RNA gene\t'
        'NR_000001.1|Bacillus subtilis 16S ribosomal RNA gene\n'
        'NR_000002.1 Escherichia coli 16S ribosomal RNA gene\t'
        'NR_000002.1|Escherichia coli 16S ribosomal RNA gene\n',
        encoding='utf-8',
    )
    monkeypatch.setattr(
        'olctools.database_setup.database_setup.SIXTEENS_SEQUENCE_FILE',
        str(sequence_file),
    )
    monkeypatch.setattr(
        'olctools.database_setup.database_setup.SIXTEENS_RENAMING_FILE',
        str(renaming_file),
    )
    monkeypatch.setattr(
        'olctools.database_setup.database_setup.SIXTEENS_FETCH_BATCH_SIZE',
        1,
    )
    monkeypatch.setattr(
        'olctools.database_setup.database_setup.time.sleep',
        lambda _seconds: None,
    )
    sequences = {
        'NR_000001.1': ('Bacillus subtilis', 'ACGTACGT'),
        'NR_000002.1': ('Escherichia coli', 'TTGGAACC'),
    }
    fetched_batches = []
    kma_commands = []

    def fake_urlopen(request, **_kwargs):
        batch = parse_qs(request.data.decode('ascii'))['id'][0].split(',')
        fetched_batches.append(batch)
        payload = ''.join(
            f'>{accession} {sequences[accession][0]}\n'
            f'{sequences[accession][1]}\n'
            for accession in batch
        )
        return io.BytesIO(payload.encode('utf-8'))

    def fake_run_subprocess(*, command, check):
        assert check is True
        kma_commands.append(shlex.split(command))
        prefix = Path(kma_commands[-1][
            kma_commands[-1].index('-o') + 1
        ])
        for suffix in ('.name', '.length.b', '.seq.b', '.comp.b'):
            Path(f'{prefix}{suffix}').write_text(
                'index', encoding='utf-8'
            )
        return '', ''

    monkeypatch.setattr(
        'olctools.database_setup.database_setup.urllib.request.urlopen',
        fake_urlopen,
    )
    monkeypatch.setattr(
        'olctools.database_setup.database_setup.run_subprocess',
        fake_run_subprocess,
    )

    setup.sixteens_refseq_targets(setup.database_path)

    reference_path = (
        Path(setup.database_path)
        / 'sixteens_refseq'
        / 'sixteens_full'
    )
    bait_fasta = reference_path / 'bait' / 'bacterial_filtered.fa'
    assert '>NR_000001.1|Bacillus subtilis 16S ribosomal RNA gene' in (
        bait_fasta.read_text(encoding='utf-8')
    )
    assert '>NR_000002.1|Escherichia coli 16S ribosomal RNA gene' in (
        (reference_path / 'genera' / 'Escherichia' / 'Escherichia.fa')
        .read_text(encoding='utf-8')
    )
    assert fetched_batches == [['NR_000001.1'], ['NR_000002.1']]
    assert len(kma_commands) == 1
    assert kma_commands[0][:3] == ['kma', 'index', '-i']
    assert Path(kma_commands[0][3]).parts[-3:] == (
        'sixteens_full', 'bait', 'bacterial_filtered.fa'
    )
    assert Path(
        kma_commands[0][kma_commands[0].index('-o') + 1]
    ).parts[-3:] == ('sixteens_full', 'kma', 'sixteens')
    assert setup._database_is_complete('.sixteens_refseq.complete')

    sequence_file.write_text(
        'NR_000001.1\nNR_000002.1\nNR_000003.1\n',
        encoding='utf-8',
    )
    assert not setup._database_is_complete('.sixteens_refseq.complete')


def test_sixteens_refseq_targets_rejects_incomplete_efetch_response(
    tmp_path, monkeypatch
):
    setup = _setup(tmp_path)
    sequence_file = tmp_path / 'sequence.txt'
    sequence_file.write_text('NR_000001.1\n', encoding='utf-8')
    renaming_file = tmp_path / 'renaming.csv'
    renaming_file.write_text(
        'NR_000001.1 Bacillus subtilis 16S ribosomal RNA gene\t'
        'NR_000001.1|Bacillus subtilis 16S ribosomal RNA gene\n',
        encoding='utf-8',
    )
    monkeypatch.setattr(
        'olctools.database_setup.database_setup.SIXTEENS_SEQUENCE_FILE',
        str(sequence_file),
    )
    monkeypatch.setattr(
        'olctools.database_setup.database_setup.SIXTEENS_RENAMING_FILE',
        str(renaming_file),
    )
    monkeypatch.setattr(
        'olctools.database_setup.database_setup.urllib.request.urlopen',
        lambda *_args, **_kwargs: io.BytesIO(b''),
    )

    with pytest.raises(RuntimeError, match='different accession set'):
        setup.sixteens_refseq_targets(setup.database_path)

    assert not os.path.exists(
        os.path.join(setup.database_path, '.sixteens_refseq.complete')
    )
    assert not os.path.exists(
        os.path.join(setup.database_path, 'sixteens_refseq')
    )


def test_install_cowbat_adds_amr_and_virulence_databases(tmp_path):
    setup = _setup(tmp_path, analysis_type='cowbat')
    setup.sipprverse_targets = Mock()
    setup.sixteens_refseq_targets = Mock()
    setup.shiga_toxin_targets = Mock()
    setup.confindr_targets = Mock()
    setup.rmlst = Mock()
    setup.bakta_database = Mock()
    setup.gtdbtk_database = Mock()
    setup.mash = Mock()
    setup._mlst_wrapper = Mock()
    setup._cge_db_downloader_wrapper = Mock()
    setup._validate_credentials = Mock()

    setup.install('cowbat')

    setup.sixteens_refseq_targets.assert_called_once_with(
        setup.database_path
    )
    assert os.path.basename(setup.database_path) == (
        f'cowbat-{datetime.now():%y%m%d}'
    )
    setup.bakta_database.assert_called_once_with(
        setup.database_path, '/etc/ssl/certs/ca-certificates.crt'
    )
    setup.gtdbtk_database.assert_called_once_with(
        setup.database_path, '/etc/ssl/certs/ca-certificates.crt'
    )
    assert setup._cge_db_downloader_wrapper.call_args_list == [
        ((setup.database_path, 'resfinder'),),
        ((setup.database_path, 'virulence'),),
    ]


def test_custom_databases_skips_unused_archive_directory(tmp_path):
    setup = _setup(tmp_path)
    database_path = tmp_path / 'archive-root'
    database_path.mkdir()
    archive_path = tmp_path / 'targets.tar.gz'
    content = b'>target\nACGT\n'
    with tarfile.open(archive_path, 'w:gz') as archive:
        for name in (
            'sixteens_full/bait/targets.fa',
            'GDCS/targets.fa',
            'genesippr/targets.fa',
        ):
            member = tarfile.TarInfo(name)
            member.size = len(content)
            archive.addfile(member, io.BytesIO(content))

    DatabaseSetup.decompress(
        database_path=str(database_path),
        database_name='sipprverse_targets',
        compression='tar.gz',
        compressed_file=str(archive_path),
        excluded_paths=('genesippr',),
    )

    assert (
        database_path / 'sixteens_full' / 'bait' / 'targets.fa'
    ).read_bytes() == content
    assert (database_path / 'GDCS' / 'targets.fa').read_bytes() == content
    assert not (database_path / 'genesippr').exists()
    assert not archive_path.exists()


def test_custom_databases_rejects_tar_path_traversal(tmp_path):
    database_path = tmp_path / 'archive-root'
    database_path.mkdir()
    archive_path = tmp_path / 'unsafe.tar.gz'
    with tarfile.open(archive_path, 'w:gz') as archive:
        member = tarfile.TarInfo('../outside.txt')
        member.size = 1
        archive.addfile(member, io.BytesIO(b'x'))

    with pytest.raises(ValueError, match='escapes'):
        DatabaseSetup.decompress(
            database_path=str(database_path),
            database_name='unsafe',
            compression='tar.gz',
            compressed_file=str(archive_path),
        )

    assert not (tmp_path / 'outside.txt').exists()


def test_shiga_toxin_setup_downloads_pinned_poresippr_fasta(tmp_path):
    setup = _setup(tmp_path)
    content = b'>operon\n' + (b'A' * 200)
    urlopen = 'olctools.database_setup.database_setup.urllib.request.urlopen'
    with patch(urlopen, return_value=io.BytesIO(content)) as download:
        setup.shiga_toxin_targets(database_path=setup.database_path)

    download.assert_called_once_with(
        'https://raw.githubusercontent.com/OLC-Bioinformatics/PoreSippR-GUI/'
        '121cdb065f46f71dc4e39ff6da98ce2f6c414915/PoreSippRDB_240509.fasta',
        context=setup.context,
        timeout=60,
    )
    fasta = (
        tmp_path / 'databases' / 'shiga_toxin'
        / 'PoreSippRDB_240509.fasta'
    )
    assert fasta.read_bytes() == content


def test_confindr_setup_downloads_public_targets_and_sketch(tmp_path):
    setup = _setup(tmp_path)
    sketch_content = b'ConFindr mash sketch'
    output_path = os.path.join(setup.database_path, 'ConFindr')

    def create_target_fastas(*, output_folder):
        for genus in ('Escherichia', 'Salmonella', 'Listeria'):
            fasta_path = os.path.join(
                output_folder, f'{genus}_db_cgderived.fasta'
            )
            with open(fasta_path, 'w', encoding='utf-8') as fasta:
                fasta.write('>target\n' + ('ACGT\n' * 30))

    with patch(
        'confindr_src.methods.download_cgmlst_derived_data',
        side_effect=create_target_fastas,
    ) as download_targets, patch(
        'olctools.database_setup.database_setup.urllib.request.urlopen',
        return_value=io.BytesIO(sketch_content),
    ) as download:
        setup.confindr_targets(setup.database_path, 'ConFindr')

    download_targets.assert_called_once_with(output_folder=output_path)
    download.assert_called_once_with(
        'https://github.com/OLC-Bioinformatics/ConFindr/raw/master/'
        'refseq_sketch/refseq.msh',
        context=setup.context,
        timeout=60,
    )
    sketch = tmp_path / 'databases' / 'ConFindr' / 'refseq.msh'
    assert sketch.read_bytes() == sketch_content


def test_confindr_is_incomplete_without_native_mash_sketch(tmp_path):
    setup = _setup(tmp_path)
    database_path = tmp_path / 'databases' / 'ConFindr'
    database_path.mkdir()
    for genus in ('Escherichia', 'Salmonella', 'Listeria'):
        (database_path / f'{genus}_db_cgderived.fasta').write_text(
            '>target\n' + ('ACGT\n' * 30), encoding='utf-8'
        )

    assert not setup._database_is_complete('ConFindr')


def test_confindr_repairs_missing_sketch_without_redownloading_targets(
    tmp_path
):
    setup = _setup(tmp_path)
    database_path = tmp_path / 'databases' / 'ConFindr'
    database_path.mkdir()
    for genus in ('Escherichia', 'Salmonella', 'Listeria'):
        (database_path / f'{genus}_db_cgderived.fasta').write_text(
            '>target\n' + ('ACGT\n' * 30), encoding='utf-8'
        )
    sketch_content = b'ConFindr mash sketch'

    with patch(
        'confindr_src.methods.download_cgmlst_derived_data'
    ) as download_targets, patch(
        'olctools.database_setup.database_setup.urllib.request.urlopen',
        return_value=io.BytesIO(sketch_content),
    ):
        setup.confindr_targets(setup.database_path, 'ConFindr')

    download_targets.assert_not_called()
    assert (database_path / 'refseq.msh').read_bytes() == sketch_content


def test_cge_git_database_clone_disables_certificate_verification(tmp_path):
    setup = _setup(tmp_path)
    setup.database_clone = Mock()
    database_path = tmp_path / 'databases' / 'resfinder'
    database_path.mkdir()
    (database_path / 'combinedtargets.fasta').write_text(
        '>' + ('target\nACGT\n' * 20),
        encoding='utf-8',
    )

    setup.cge_db_downloader(
        database_path=setup.database_path,
        analysistype='resfinder',
        dbname='resfinder_db',
    )

    command = setup.database_clone.call_args.args[0]
    assert command.startswith(
        'GIT_TERMINAL_PROMPT=0 git -c http.sslVerify=false clone '
    )


def test_database_clone_logs_output_and_checks_success(tmp_path, caplog):
    with patch(
        'olctools.database_setup.database_setup.run_subprocess',
        return_value=('clone stdout', 'clone stderr'),
    ) as run_subprocess:
        with caplog.at_level(logging.INFO):
            DatabaseSetup.database_clone(
                'git clone example', str(tmp_path)
            )

    run_subprocess.assert_called_once_with('git clone example', check=True)
    assert 'Cloning database into' in caplog.text
    assert 'Clone output: clone stdout' in caplog.text
    assert 'Clone messages: clone stderr' in caplog.text
    assert 'Database clone completed' in caplog.text


def test_database_clone_logs_and_raises_on_failure(tmp_path, caplog):
    with patch(
        'olctools.database_setup.database_setup.run_subprocess',
        side_effect=RuntimeError('fatal: repository unavailable'),
    ):
        with caplog.at_level(logging.ERROR):
            with pytest.raises(RuntimeError, match='repository unavailable'):
                DatabaseSetup.database_clone(
                    'git clone example', str(tmp_path)
                )

    assert 'Database clone failed' in caplog.text
    assert 'fatal: repository unavailable' in caplog.text


def test_database_clone_reuses_existing_checkout(tmp_path):
    database_path = tmp_path / 'database'
    git_path = database_path / '.git'
    git_path.mkdir(parents=True)
    (git_path / 'HEAD').write_text('ref: refs/heads/main\n', encoding='utf-8')

    with patch(
        'olctools.database_setup.database_setup.run_subprocess'
    ) as run_subprocess:
        DatabaseSetup.database_clone('git clone example', str(database_path))

    run_subprocess.assert_not_called()


def test_database_download_ignores_legacy_shared_completion_marker(tmp_path):
    setup = _setup(tmp_path)
    database_path = tmp_path / 'download'
    database_path.mkdir()
    (database_path / 'complete').touch()
    output_file = database_path / 'reference.msh'

    def write_download(_url, output_path, _context):
        with open(output_path, 'wb') as output:
            output.write(b'valid payload')

    with patch.object(
        setup,
        'url_request',
        side_effect=write_download,
    ) as download:
        setup.database_download(
            str(output_file),
            'https://example.org/reference.msh',
            str(database_path),
            complete=True,
        )

    download.assert_called_once()
    assert output_file.read_bytes() == b'valid payload'
    assert (database_path / 'reference.msh.complete').is_file()


@pytest.mark.parametrize(
    ('analysis_type', 'repository'),
    (
        ('resfinder', 'resfinder_db'),
        ('virulence', 'virulencefinder_db'),
    ),
)
def test_cge_wrapper_uses_expected_bitbucket_repository(
    tmp_path, analysis_type, repository
):
    setup = _setup(tmp_path)
    setup.database_clone = Mock()
    database_path = tmp_path / 'databases' / analysis_type
    database_path.mkdir()
    (database_path / 'combinedtargets.fasta').write_text(
        '>' + ('target\nACGT\n' * 20),
        encoding='utf-8',
    )
    with patch(
        'olctools.database_setup.database_setup.combinetargets'
    ):
        setup._cge_db_downloader_wrapper(
            setup.database_path,
            analysis_type,
        )

    command = setup.database_clone.call_args.args[0]
    assert (
        f'https://bitbucket.org/genomicepidemiology/{repository}.git'
        in command
    )


def test_rmlst_auth_falls_back_to_manual_verifier_without_chrome(
    tmp_path,
):
    from olctools.database_setup import rest_auth_class

    rest = rest_auth_class.REST.__new__(rest_auth_class.REST)
    rest.logger = logging.getLogger('test-rmlst-auth')
    rest.test_web_url = 'https://pubmlst.org/authorize'
    rest.request_token = 'request-token'
    rest.request_secret = 'request-secret'
    rest.access_token_url = 'https://pubmlst.org/access-token'
    rest.consumer_key = 'consumer-key'
    rest.consumer_secret = 'consumer-secret'
    rest.credentials_file = str(tmp_path / 'missing.credentials')
    rest.encrypt_credentials = Mock(return_value=('username', 'password'))
    rest.write_token = Mock()

    response = Mock(status_code=200)
    response.json.return_value = {
        'oauth_token': 'access-token',
        'oauth_token_secret': 'access-secret',
    }
    session = Mock()
    session.get.return_value = response

    with patch.object(
        rest_auth_class.chromedriver_autoinstaller,
        'install',
        side_effect=ValueError('No chrome executable found on PATH'),
    ), patch.object(rest_auth_class, 'OAuth1Session', return_value=session), \
            patch('builtins.input', return_value='browser-verifier') as prompt:
        rest.get_access_token()

    prompt.assert_called_once_with('Enter oauth_verifier from browser: ')
    session.get.assert_called_once_with(
        rest.access_token_url,
        verify=False,
        params={'oauth_verifier': 'browser-verifier'},
    )


def test_rmlst_session_token_passes_empty_params_to_rauth(tmp_path):
    from olctools.database_setup import rest_auth_class

    rest = rest_auth_class.REST.__new__(rest_auth_class.REST)
    rest.file_path = str(tmp_path)
    rest.consumer_key = 'consumer-key'
    rest.consumer_secret = 'consumer-secret'
    rest.access_token = 'access-token'
    rest.access_secret = 'access-secret'
    rest.session_token_url = 'https://pubmlst.org/session-token'
    rest.logger = Mock()
    rest.write_token = Mock()

    response = Mock(
        status_code=200,
        headers={},
        text='',
    )
    response.json.return_value = {
        'oauth_token': 'session-token',
        'oauth_token_secret': 'session-secret',
    }
    session = Mock()
    session.get.return_value = response

    with patch.object(rest_auth_class, 'OAuth1Session', return_value=session):
        rest.get_session_token()

    session.get.assert_called_once_with(
        rest.session_token_url,
        verify=False,
        params={},
    )
    rest.write_token.assert_called_once_with(
        'session_token', 'session-token', 'session-secret'
    )


def test_rmlst_route_passes_empty_params_to_rauth():
    from olctools.database_setup import rest_auth_class

    rest = rest_auth_class.REST.__new__(rest_auth_class.REST)
    rest.consumer_key = 'consumer-key'
    rest.consumer_secret = 'consumer-secret'
    rest.session_token = 'session-token'
    rest.session_secret = 'session-secret'
    rest.test_rest_url = 'https://pubmlst.org/rest'
    session = Mock()
    session.get.return_value = Mock(status_code=404)

    with patch.object(rest_auth_class, 'OAuth1Session', return_value=session):
        rest.get_route()

    session.get.assert_called_once_with(
        rest.test_rest_url,
        verify=False,
        params={},
    )


def test_install_rejects_unknown_analysis_type(tmp_path):
    setup = _setup(tmp_path)
    with pytest.raises(ValueError, match='analysis_type'):
        setup.install('unknown')


def test_install_fails_when_geneseekr_download_has_no_targets(tmp_path):
    setup = DatabaseSetup(
        database_path=str(tmp_path / 'databases'),
        credentials=str(tmp_path / 'credentials'),
    )
    setup.sipprverse_targets = Mock()
    setup.geneseekr_targets = Mock()
    setup.shiga_toxin_targets = Mock()
    setup._validate_credentials = Mock()

    with pytest.raises(FileNotFoundError, match='GeneSeekr target FASTAs'):
        setup.install('teacup')

    setup.geneseekr_targets.assert_called_once_with(
        database_path=setup.database_path
    )
    setup.sipprverse_targets.assert_not_called()


def test_geneseekr_targets_uses_published_figshare_file(tmp_path):
    setup = _setup(tmp_path)
    setup.custom_databases = Mock()

    setup.geneseekr_targets(database_path=setup.database_path)

    setup.custom_databases.assert_called_once_with(
        database_path=setup.database_path,
        database_name='GeneSeekr',
        download_id='70124430',
        compression='tar.gz',
        complete=True,
    )


def test_rmlst_setup_passes_log_level_and_mirrors_consumer_path(
    tmp_path,
    monkeypatch,
):
    credentials = tmp_path / 'credentials'
    credentials.mkdir()
    (credentials / 'secret.txt').write_text('key\nsecret\n', encoding='utf-8')
    database_path = tmp_path / 'databases'
    database_path.mkdir()
    received_args = {}

    class FakeRMLSTDownload:
        def __init__(self, args):
            received_args['logging'] = args.logging

        def get_rmlst_helper(self):
            rmlst_path = database_path / 'rMLST'
            rmlst_path.mkdir(parents=True)
            profile = rmlst_path / 'profile.txt'
            profile.write_text('profile\t' + ('x' * 110), encoding='utf-8')
            combined_fasta = rmlst_path / 'rMLST_combined.fasta'
            combined_fasta.write_text(
                '>allele\n' + ('ACGT' * 40) + '\n',
                encoding='utf-8',
            )

    def build_kma_index(command, *, check):
        received_args['index_command'] = command
        received_args['check'] = check
        prefix = database_path / 'rmlst' / 'rmlst'
        for suffix in ('.name', '.length.b', '.seq.b', '.comp.b'):
            (prefix.parent / f'{prefix.name}{suffix}').write_text(
                'index', encoding='utf-8'
            )
        return '', ''

    fake_module = types.ModuleType('olctools.database_setup.get_rmlst')
    fake_module.Get = FakeRMLSTDownload
    monkeypatch.setitem(
        sys.modules,
        'olctools.database_setup.get_rmlst',
        fake_module,
    )
    monkeypatch.setattr(
        'olctools.database_setup.database_setup.run_subprocess',
        build_kma_index,
    )

    DatabaseSetup.rmlst(str(database_path), str(credentials))

    assert received_args['logging'] == 'INFO'
    assert received_args['check'] is True
    assert 'rMLST_combined.fasta' in received_args['index_command']
    assert received_args['index_command'].endswith(
        '-o ' + str(database_path / 'rmlst' / 'rmlst') + ' -ME'
    )
    assert (database_path / 'rMLST' / 'complete').is_file()
    assert (database_path / 'rmlst' / 'profile.txt').is_file()
    assert (database_path / 'rmlst' / 'rmlst.length.b').is_file()


def _write_bakta_database(database_path, *, major=6, include_required=True):
    database_path.mkdir(parents=True, exist_ok=True)
    (database_path / 'version.json').write_text(
        f'{{"date":"2024-01-19","major":{major},"minor":1,'
        '"type":"full","dependencies":[{"name":"AMRFinderPlus",'
        '"release":"2024-12-18.1"}]}',
        encoding='utf-8',
    )
    if include_required:
        for filename in BAKTA_DB_REQUIRED_FILES:
            (database_path / filename).write_text('data', encoding='utf-8')
        amrfinder_root = database_path / 'amrfinderplus-db'
        amrfinder_version = amrfinder_root / '2024-12-18.1'
        amrfinder_version.mkdir(parents=True, exist_ok=True)
        for filename in BAKTA_DB_AMRFINDER_REQUIRED_FILES:
            (amrfinder_version / filename).write_text(
                '2024-12-18.1' if filename == 'version.txt' else 'data',
                encoding='utf-8',
            )
        latest = amrfinder_root / 'latest'
        if latest.is_symlink():
            latest.unlink()
        latest.symlink_to('2024-12-18.1')


def test_bakta_database_download_uses_ca_bundle_and_validates_payload(
    tmp_path,
    monkeypatch,
    caplog,
):
    setup = _setup(tmp_path)
    ca_bundle = tmp_path / 'custom-ca.pem'
    ca_bundle.write_text('trusted CA bundle', encoding='utf-8')
    output_database = tmp_path / 'databases' / 'bakta' / 'db'
    _write_bakta_database(output_database, major=5)
    received = {}

    def download(command):
        received['command'] = command
        command_args = shlex.split(command)
        staging_path = command_args[command_args.index('-v') + 1].split(
            ':', maxsplit=1
        )[0]
        _write_bakta_database(
            Path(staging_path) / 'db'
        )
        return '', 'AMRFinderPlus failed! bundled release is still present'

    monkeypatch.setattr(
        'olctools.database_setup.database_setup.shutil.which',
        lambda executable: '/usr/bin/docker',
    )
    monkeypatch.setattr(
        'olctools.database_setup.database_setup.run_subprocess', download
    )

    setup.bakta_database(setup.database_path, str(ca_bundle))

    assert BAKTA_DB_IMAGE in received['command']
    assert f'{tmp_path}/databases/bakta/.bakta-download-' in (
        received['command']
    )
    assert (
        f'{ca_bundle}:/etc/ssl/certs/ca-certificates.crt:ro'
        in received['command']
    )
    assert 'bakta_db download --type full --output /db' in received['command']
    assert 'optional AMRFinderPlus update failed' in caplog.text
    backup_database = tmp_path / 'databases' / 'bakta' / 'db-v5.1'
    assert (backup_database / 'version.json').is_file()
    assert setup._is_valid_bakta_database(str(output_database))
    assert setup._database_is_complete('bakta')


def test_bakta_database_validation_requires_bundled_amrfinder_release(
    tmp_path,
):
    database_path = tmp_path / 'bakta' / 'db'
    _write_bakta_database(database_path)

    (database_path / 'amrfinderplus-db' / 'latest' / 'AMRProt.fa.pin').unlink()

    assert not DatabaseSetup._is_valid_bakta_database(str(database_path))


def test_bakta_database_rejects_unreadable_ca_bundle(tmp_path, monkeypatch):
    setup = _setup(tmp_path)

    with pytest.raises(FileNotFoundError, match='CA bundle'):
        setup.bakta_database(setup.database_path, str(tmp_path / 'missing.pem'))


def test_bakta_database_requires_docker(tmp_path, monkeypatch):
    setup = _setup(tmp_path)
    ca_bundle = tmp_path / 'custom-ca.pem'
    ca_bundle.write_text('trusted CA bundle', encoding='utf-8')
    monkeypatch.setattr(
        'olctools.database_setup.database_setup.shutil.which',
        lambda executable: None,
    )

    with pytest.raises(RuntimeError, match='Docker is required'):
        setup.bakta_database(setup.database_path, str(ca_bundle))


def test_bakta_database_rejects_schema_5(tmp_path):
    """Reject the old database schema used by the prior runtime."""
    setup = _setup(tmp_path)
    output_database = (
        tmp_path / 'databases' / 'bakta' / 'db'
    )
    _write_bakta_database(output_database, major=5)

    assert not setup._database_is_complete('bakta')


def test_bakta_database_rejects_incomplete_or_incompatible_download(
    tmp_path,
    monkeypatch,
):
    setup = _setup(tmp_path)
    ca_bundle = tmp_path / 'custom-ca.pem'
    ca_bundle.write_text('trusted CA bundle', encoding='utf-8')
    output_database = tmp_path / 'databases' / 'bakta' / 'db'

    def incomplete_download(command):
        assert 'bakta_db download' in command
        command_args = shlex.split(command)
        staging_path = command_args[command_args.index('-v') + 1].split(
            ':', maxsplit=1
        )[0]
        _write_bakta_database(
            Path(staging_path) / 'db',
            include_required=False,
        )
        return '', ''

    monkeypatch.setattr(
        'olctools.database_setup.database_setup.shutil.which',
        lambda executable: '/usr/bin/docker',
    )
    monkeypatch.setattr(
        'olctools.database_setup.database_setup.run_subprocess',
        incomplete_download,
    )

    with pytest.raises(RuntimeError, match='incomplete or incompatible'):
        setup.bakta_database(setup.database_path, str(ca_bundle))

    _write_bakta_database(output_database, major=4)
    assert not setup._database_is_complete('bakta')
    _write_bakta_database(output_database, major=5)
    assert not setup._database_is_complete('bakta')


def _write_gtdbtk_database(database_path, *, release='r226'):
    (database_path / 'metadata').mkdir(parents=True, exist_ok=True)
    (database_path / 'metadata' / 'metadata.txt').write_text(
        f'VERSION_DATA={release}\n',
        encoding='utf-8',
    )
    for relative_path in (
        'radii/gtdb_radii.tsv',
        'taxonomy/gtdb_taxonomy.tsv',
        f'msa/gtdb_{release}_bac120.faa',
        f'mrca_red/gtdbtk_{release}_bac120.tsv',
    ):
        output_path = database_path / relative_path
        output_path.parent.mkdir(parents=True, exist_ok=True)
        output_path.write_text('data\n', encoding='utf-8')


def test_gtdbtk_database_downloads_to_suite_path_and_validates_payload(
    tmp_path,
    monkeypatch,
):
    setup = _setup(tmp_path, analysis_type='cowbat')
    setup.database_path = os.path.join(
        setup.database_root_path, f'cowbat-{datetime.now():%y%m%d}'
    )
    ca_bundle = tmp_path / 'custom-ca.pem'
    ca_bundle.write_text('trusted CA bundle', encoding='utf-8')
    output_database = (
        tmp_path / 'databases' / f'cowbat-{datetime.now():%y%m%d}'
        / 'gtdbtk' / 'release_data'
    )
    received = {}

    def download(command, *, check):
        received['command'] = command
        received['check'] = check
        wgetrc = shlex.split(command)[0].split('=', 1)[1]
        received['wgetrc'] = open(wgetrc, encoding='utf-8').read()
        _write_gtdbtk_database(output_database)
        return '', ''

    monkeypatch.setattr(
        'olctools.database_setup.database_setup.shutil.which',
        lambda executable: '/env/bin/download-db.sh',
    )
    monkeypatch.setattr(
        'olctools.database_setup.database_setup.run_subprocess', download
    )

    setup.gtdbtk_database(setup.database_path, str(ca_bundle))

    assert received['command'].endswith(
        f'/env/bin/download-db.sh {output_database}'
    )
    assert received['check'] is True
    assert received['wgetrc'] == f'ca_certificate = {ca_bundle}\n'
    assert setup._database_is_complete('gtdbtk')


def test_gtdbtk_database_rejects_incomplete_payload(tmp_path, monkeypatch):
    setup = _setup(tmp_path, analysis_type='cowbat')
    setup.database_path = os.path.join(
        setup.database_root_path, f'cowbat-{datetime.now():%y%m%d}'
    )
    output_database = (
        tmp_path / 'databases' / f'cowbat-{datetime.now():%y%m%d}'
        / 'gtdbtk' / 'release_data'
    )
    ca_bundle = tmp_path / 'custom-ca.pem'
    ca_bundle.write_text('trusted CA bundle', encoding='utf-8')

    def incomplete_download(command, *, check):
        _write_gtdbtk_database(output_database)
        (output_database / 'taxonomy' / 'gtdb_taxonomy.tsv').unlink()
        return '', ''

    monkeypatch.setattr(
        'olctools.database_setup.database_setup.shutil.which',
        lambda executable: '/env/bin/download-db.sh',
    )
    monkeypatch.setattr(
        'olctools.database_setup.database_setup.run_subprocess',
        incomplete_download,
    )

    with pytest.raises(RuntimeError, match='incomplete or invalid'):
        setup.gtdbtk_database(setup.database_path, str(ca_bundle))