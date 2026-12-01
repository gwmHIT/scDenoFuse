#!/usr/bin/env python3
"""Public scDenoFuse interface; scientific computation is unchanged."""
import argparse
from pathlib import Path
import re
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent / 'bin'))
from scfusion import release


def cell_range(directory):
    mates = {}
    for path in directory.iterdir():
        match = re.fullmatch(r'([1-9][0-9]*)_([12])\.fastq(\.gz)?', path.name)
        if match and path.is_file():
            cell, mate = map(int, match.group(1, 2))
            if (cell, mate) in mates:
                raise ValueError('Multiple FASTQ files for cell {}'.format(cell))
            mates[cell, mate] = path
    cells = sorted({cell for cell, mate in mates})
    if not cells:
        raise ValueError('Expected numbered FASTQs such as 1_1.fastq.gz and 1_2.fastq.gz; '
                         'use Rename -i to number sample pairs first')
    if cells != list(range(cells[0], cells[-1] + 1)):
        raise ValueError('Cell numbers must be contiguous; identities are not renumbered')
    for cell in cells:
        if (cell, 1) not in mates or (cell, 2) not in mates:
            raise ValueError('Missing FASTQ mate for cell {}'.format(cell))
        if mates[cell, 1].suffixes != mates[cell, 2].suffixes:
            raise ValueError('FASTQ mates must use the same compression')
    return cells[0], cells[-1]


def build_parser():
    parser = argparse.ArgumentParser(description='scDenoFuse: compact results and per-cell evidence',
        epilog='Full run: scDenoFuse.py -i FASTQ -s STAR_INDEX -d REFERENCE -m MAPPABILITY -o OUTPUT')
    parser.add_argument('--version', action='version', version='scDenoFuse ' + release.VERSION)
    commands = parser.add_subparsers(dest='command', required=True)
    for name, description in [('Rename', 'Number paired FASTQs and record original sample names'),
                              ('RestoreName', 'Restore original FASTQ names from RenameList.txt')]:
        stage = commands.add_parser(name, help=description)
        stage.add_argument('-i', '-f', '--fastq', type=Path, required=True)
    for name in ('Run', 'ReadMapping', 'ReadProcessing', 'FusionCandidate', 'FusionReport',
                 'Filter', 'Clean', 'BuildSTARIndex', 'Index'):
        stage = commands.add_parser(name, help={
            'Run': 'Run the full pipeline and retain all intermediate files',
            'Clean': 'Remove the entire work directory after validating the final results',
        }.get(name, name))
        if name not in ('BuildSTARIndex', 'Index'):
            stage.add_argument('-o', '--output', type=Path, required=True)
        if name in ('Run', 'ReadMapping'):
            stage.add_argument('-i', '-f', '--fastq', type=Path, required=True)
        if name in ('Run', 'ReadMapping', 'BuildSTARIndex'):
            stage.add_argument('-s', '--star-index', type=Path, required=True)
        if name not in ('ReadMapping', 'BuildSTARIndex', 'Clean'):
            stage.add_argument('-d', '--reference', type=Path, required=True)
        if name in ('Run', 'ReadProcessing'):
            stage.add_argument('-m', '--mappability', type=Path, required=True)
        if name in ('BuildSTARIndex', 'Index'):
            stage.add_argument('-g', '--genome', type=Path, required=True)
            stage.add_argument('-a', '--annotation', type=Path, required=True)
        if name not in ('Index', 'Clean'):
            stage.add_argument('-t', '--threads', type=int, help='Thread budget (default: 16)')
        if name in ('Run', 'FusionReport', 'Filter'):
            stage.add_argument('--background-filter', choices=('on', 'off'),
                               help='Use the bundled hg38 recurrent-breakpoint filter (default: on)')
        if name == 'Run':
            # Compatibility with previous versions. Run always retains work.
            stage.add_argument('--keep-work', '--keep-star', dest='keep_star', action='store_true',
                               help=argparse.SUPPRESS)
    return parser


def main(argv=None):
    values = list(sys.argv[1:] if argv is None else argv)
    if values and values[0].startswith('-') and values[0] not in ('-h', '--help', '--version'):
        values.insert(0, 'Run')
    parser = build_parser()
    args = parser.parse_args(values)
    if getattr(args, 'threads', None) is not None and args.threads < 1:
        parser.error('threads must be positive')
    try:
        if args.command in ('Rename', 'RestoreName'):
            from scfusion.indexing import rename
            args.file_dir = args.fastq.expanduser()
            return rename(args, restore=args.command == 'RestoreName')
        bounds = cell_range(args.fastq.expanduser()) if hasattr(args, 'fastq') else None
        return release.run(args, bounds)
    except (OSError, ValueError, RuntimeError) as error:
        parser.exit(1, 'scDenoFuse: {}\n'.format(error))


if __name__ == '__main__':
    main()
