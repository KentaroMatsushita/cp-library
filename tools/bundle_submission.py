#!/usr/bin/env python3
"""Flatten an explicitly named local main and its published library includes.

Use: python3 tools/bundle_submission.py a.cpp -o submission.cpp
Only the named main may be outside the publication boundary. Quoted includes
are resolved against published library paths, never the private main directory.
Unresolved local/macro includes fail before any output is written.
"""
import argparse
from pathlib import Path

from bundle import BundleError, Bundler
from library import ROOT


class SubmissionBundler(Bundler):
    ENTRY = '__cp_submission__.cpp'

    def __init__(self, main_path, root=ROOT, allowed=None):
        self.main_path = Path(main_path).resolve()
        if not self.main_path.is_file():
            raise BundleError(f'Main source is not a file: {main_path}')
        super().__init__(root, allowed)
        self.allowed.add(self.ENTRY)

    def checked_path(self, path):
        if path == self.ENTRY:
            return self.main_path
        return super().checked_path(path)

    def submission(self):
        result = self.bundle(self.ENTRY)
        if result.unresolved:
            raise BundleError('Unresolved local includes: ' + ', '.join(result.unresolved))
        return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('main', type=Path, help='Local main source, e.g. a.cpp')
    parser.add_argument('-o', '--output', type=Path, help='Submission file; omit for stdout')
    args = parser.parse_args()
    try:
        bundler = SubmissionBundler(args.main)
        if args.output and (args.output.resolve() == bundler.main_path or
                            (args.output.exists() and args.output.samefile(bundler.main_path))):
            raise BundleError('Output must differ from the input main source')
        result = bundler.submission()
        if args.output:
            args.output.write_text(result.code, encoding='utf-8')
        else:
            print(result.code, end='')
    except (BundleError, OSError, UnicodeError) as error:
        parser.error(str(error))


if __name__ == '__main__':
    main()
