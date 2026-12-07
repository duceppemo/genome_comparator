"""Discover input sequence files and group them into samples."""

import logging
import os
import re
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path

log = logging.getLogger(__name__)

FASTA_EXTENSIONS = ('.fna', '.fasta', '.fa', '.fas')
FASTQ_EXTENSIONS = ('.fastq', '.fq')
COMPRESSION_EXTENSIONS = ('', '.gz')

# Paired-end / multi-file suffixes stripped from fastq file names to get the sample name.
# e.g. "S1_R1.fastq.gz", "S1_S12_L001_R2_001.fastq.gz", "SRR123_1.fastq.gz"
READ_SUFFIX = re.compile(r'_R?[12](_001)?$')

# Illumina sample number, with or without the lane: "Iso1_S12_L001" -> "Iso1", "_S12"
ILLUMINA_SUFFIX = re.compile(r'(?P<name>.+)(?P<number>_S\d+)(_L\d{3})?', re.IGNORECASE)

# Added by some assemblers, e.g. MEGAHIT: "Iso1.contigs.fa"
ASSEMBLY_SUFFIX = re.compile(r'(?P<name>.+)\.contigs', re.IGNORECASE)


class SampleError(Exception):
    pass


@dataclass
class Sample:
    name: str
    file_type: str  # 'fasta' or 'fastq'
    files: list = field(default_factory=list)

    @property
    def is_fastq(self):
        return self.file_type == 'fastq'


def split_extension(filename):
    """
    Return (stem, file_type) for a supported sequence file, or None if the file is not supported.

    Only the known extension is removed, so dots elsewhere in the name are kept
    (e.g. "E.coli_K12.v2.fasta.gz" -> "E.coli_K12.v2").
    """
    lower = filename.lower()
    for file_type, extensions in (('fasta', FASTA_EXTENSIONS), ('fastq', FASTQ_EXTENSIONS)):
        for ext in extensions:
            for comp in COMPRESSION_EXTENSIONS:
                suffix = ext + comp
                if lower.endswith(suffix) and len(filename) > len(suffix):
                    return filename[:-len(suffix)], file_type
    return None


def sample_name_from_file(filename):
    """
    Return (sample_name, long_name, file_type) or None if the file is not a supported sequence file.

    The long name still has the Illumina sample number (fastq) or ".contigs" (fasta). It tells apart different
    samples that have the same name without it, e.g. "Farm_S1_R1.fastq" and "Farm_S2_R1.fastq".
    """
    parsed = split_extension(filename)
    if parsed is None:
        return None
    stem, file_type = parsed
    if file_type == 'fastq':
        stem = READ_SUFFIX.sub('', stem) or stem
        match = ILLUMINA_SUFFIX.fullmatch(stem)
        if match:
            return match['name'], match['name'] + match['number'], file_type  # Lanes are always combined
    else:
        match = ASSEMBLY_SUFFIX.fullmatch(stem)
        if match:
            return match['name'], stem, file_type
    return stem, stem, file_type


def choose_names(short_names):
    """
    Use the short name of each sample, or its long name if the short one is shared with another sample.

    :param short_names: dict {long_name: short_name}
    :return: dict {long_name: sample_name}, without duplicated sample names
    """
    names = dict(short_names)
    while True:
        counts = Counter(names.values())
        shared = [long for long, name in names.items() if counts[name] > 1 and name != long]
        if not shared:
            return names
        # Going back to a long name can clash with the short name of another sample, so check again
        names.update((long, long) for long in shared)


def find_samples(input_folder, exclude=()):
    """
    Recursively look for fasta/fastq files and group them per sample.

    Fastq files sharing a sample name (e.g. R1/R2) are grouped together and sketched as one sample.
    Samples that only differ by their Illumina sample number or ".contigs" keep it in their name.
    Every other name collision is an error, because silently merging different genomes would
    produce a wrong distance matrix.

    :param input_folder: folder to search recursively
    :param exclude: folders to skip (e.g. the output folder if it is nested in the input folder)
    :return: dict {sample_name: Sample}, sorted by sample name
    """
    exclude = {Path(p).resolve() for p in exclude}
    found = list()
    samples = dict()
    errors = list()

    for root, dirs, filenames in os.walk(input_folder):
        # Prune excluded folders and keep traversal order deterministic
        dirs[:] = sorted(d for d in dirs if Path(root, d).resolve() not in exclude)
        for filename in sorted(filenames):
            parsed = sample_name_from_file(filename)
            if parsed is not None:  # Ignore other files
                found.append((os.path.join(root, filename), *parsed))

    short_names = {long_name: name for _, name, long_name, _ in found}
    names = choose_names(short_names)
    kept = sorted(long_name for long_name, name in names.items() if name != short_names[long_name])
    if kept:
        log.warning('%d sample(s) keep the "_S<number>" or ".contigs" of their file name, because other samples have '
                    'the same name without it: %s', len(kept), ', '.join(kept))

    for file_path, _, long_name, file_type in found:
        name = names[long_name]
        filename = os.path.basename(file_path)
        sample = samples.get(name)
        if sample is None:
            samples[name] = Sample(name, file_type, [file_path])
        elif sample.file_type != file_type:
            errors.append('Sample "{}" has both fasta and fastq files: {}'.format(
                name, ', '.join(sample.files + [file_path])))
        elif file_type == 'fasta':
            errors.append('Sample name "{}" is shared by several fasta files: {}'.format(
                name, ', '.join(sample.files + [file_path])))
        elif filename in {os.path.basename(f) for f in sample.files}:
            errors.append('File "{}" found in several folders: {}'.format(
                filename, ', '.join(sample.files + [file_path])))
        else:
            sample.files.append(file_path)

    if errors:
        raise SampleError('Ambiguous sample names. Rename or remove the offending files:\n  '
                          + '\n  '.join(errors))

    return dict(sorted(samples.items()))
