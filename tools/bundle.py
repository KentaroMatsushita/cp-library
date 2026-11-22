#!/usr/bin/env python3
"""Flatten allowlisted local includes without evaluating C++ conditionals.

Comments, string literals, and escaped newlines are recognized lexically.
Unconditional #pragma once is replaced by a per-file guard; conditional
#pragma once is rejected explicitly. The default output removes all actual
include directives; standard headers must be read by the caller beforehand.
Macro/local include operands that cannot be resolved are still reported.
Each Bundler caches an immutable source snapshot for one site build.
"""
import argparse
from dataclasses import dataclass
import hashlib
from pathlib import Path, PurePosixPath
import re

from library import ROOT, SUPPORT_FILES, sources


class BundleError(ValueError):
    pass


@dataclass
class Bundle:
    code: str
    dependencies: list[str]
    unresolved: list[str]
    required_includes: list[str]


@dataclass
class SourceLine:
    number: int
    original: str
    visible: str
    offsets: list[int]
    directive: bool


INCLUDE = re.compile(r'^\s*#\s*include\s*([<"])([^>"\n]+)([>"])([^\n]*)$')
PRAGMA_ONCE = re.compile(r'^\s*#\s*pragma\s+once\s*$')
RAW_STRING = re.compile(r'(?:u8|u|U|L)?R"([^\s()\\]{0,16})\(')
PP_NUMBER = re.compile(r"(?:[0-9]|\.[0-9])(?:[eEpP][+-]|[A-Za-z0-9_.]|'[A-Za-z0-9_])*")
DIRECTIVE = re.compile(r'^\s*#\s*(\w+)\b')


def source_lines(text):
    """Locate real directives while keeping original comments and raw strings.

    Backslash-newline splicing precedes comment recognition in C++. Offsets map
    the resulting logical line back to its original physical source, allowing
    include replacement without deleting surrounding multiline comments.
    """
    physical = text.splitlines(keepends=True)
    position = 0
    block_comment = False
    quote = None
    raw_end = None
    while position < len(physical):
        number = position+1
        original, scanned, offsets = '', '', []
        while position < len(physical):
            line = physical[position]
            start = len(original)
            original += line
            position += 1
            if line.endswith('\\\r\n'):
                content, continued = line[:-3], True
            elif line.endswith('\\\n'):
                content, continued = line[:-2], True
            else:
                content, continued = line, False
            scanned += content
            offsets.extend(start+index for index in range(len(content)))
            if not continued:
                break
        offsets.append(len(original))
        visible = []
        # A token begun on an earlier line also precedes any # on this line.
        first_token = -1 if raw_end is not None or quote is not None else None
        index = 0
        while index < len(scanned):
            character = scanned[index]
            if raw_end is not None:
                finish = scanned.find(raw_end, index)
                if finish < 0:
                    visible.extend('\n' if value == '\n' else ' ' for value in scanned[index:])
                    index = len(scanned)
                else:
                    finish += len(raw_end)
                    visible.extend(' ' for _ in scanned[index:finish])
                    index = finish
                    raw_end = None
                continue
            if block_comment:
                if scanned.startswith('*/', index):
                    visible.extend('  ')
                    index += 2
                    block_comment = False
                else:
                    visible.append('\n' if character == '\n' else ' ')
                    index += 1
                continue
            if quote is not None:
                visible.append(character)
                index += 1
                if character == '\\' and index < len(scanned):
                    visible.append(scanned[index])
                    index += 1
                elif character == quote:
                    quote = None
                continue
            if scanned.startswith('//', index):
                visible.extend('\n' if value == '\n' else ' ' for value in scanned[index:])
                break
            if scanned.startswith('/*', index):
                visible.extend('  ')
                index += 2
                block_comment = True
                continue
            if not character.isspace() and first_token is None:
                first_token = index
            number_match = PP_NUMBER.match(scanned, index)
            if number_match and (index == 0 or not (scanned[index-1].isalnum() or scanned[index-1] == '_')):
                visible.extend(scanned[index:number_match.end()])
                index = number_match.end()
                continue
            raw_match = RAW_STRING.match(scanned, index)
            if raw_match and (index == 0 or not (scanned[index-1].isalnum() or scanned[index-1] == '_')):
                visible.extend(scanned[index:raw_match.end()])
                index = raw_match.end()
                raw_end = ')'+raw_match[1]+'"'
                continue
            visible.append(character)
            index += 1
            if character in ('"', "'"):
                quote = character
        yield SourceLine(number, original, ''.join(visible), offsets,
                         first_token is not None and first_token >= 0 and scanned[first_token] == '#')


def include_match(line):
    if not line.directive:
        return None
    match = INCLUDE.fullmatch(line.visible.rstrip('\r\n'))
    if match and ((match[1] == '"' and match[3] != '"') or
                  (match[1] == '<' and match[3] != '>')):
        return None
    return match


def remove_directive(line, finish):
    """Remove directive tokens, keeping surrounding comments and line counts."""
    start = line.visible.index('#')
    removed = line.original[line.offsets[start]:line.offsets[finish]]
    rendered = (line.original[:line.offsets[start]]+'\n'*removed.count('\n')+
                line.original[line.offsets[finish]:])
    return rendered if rendered.endswith('\n') else rendered+'\n'


class Bundler:
    def __init__(self, root=ROOT, allowed=None):
        self.root = Path(root).resolve()
        self.allowed = set(sources()) | set(SUPPORT_FILES) if allowed is None else set(allowed)
        # A Bundler is a snapshot of immutable source files for one build.
        # Re-reading shared base headers through WSL/Windows is particularly slow.
        self._checked = {}
        self._parsed = {}
        self._resolved = {}
        self._safe_parents = set()

    def checked_path(self, path):
        if path not in self.allowed:
            raise BundleError(f'Not a published source: {path}')
        if path in self._checked:
            return self._checked[path]
        candidate = self.root / path
        if not candidate.is_file():
            raise BundleError(f'Not a published source: {path}')
        if not candidate.resolve().is_relative_to(self.root):
            raise BundleError(f'Include escapes the library: {path}')
        # Reject even an in-tree symlink: the allowlist names actual source files.
        for part in [candidate, *candidate.parents]:
            if part == self.root or part in self._safe_parents:
                continue
            if part.is_symlink():
                raise BundleError(f'Symlink in include path: {path}')
            if part != candidate:
                self._safe_parents.add(part)
        self._checked[path] = candidate
        return candidate

    def parsed_source(self, path):
        if path in self._parsed:
            return self._parsed[path]
        text = self.checked_path(path).read_text(encoding='utf-8-sig')
        lines = list(source_lines(text))
        depth = 0
        once = False
        for line in lines:
            if not line.directive:
                continue
            directive = DIRECTIVE.match(line.visible)
            if PRAGMA_ONCE.fullmatch(line.visible.rstrip('\r\n')):
                if depth:
                    raise BundleError(f'Conditional #pragma once is not supported: {path}:{line.number}')
                once = True
            if directive and directive[1] in ('if', 'ifdef', 'ifndef'):
                depth += 1
            elif directive and directive[1] == 'endif':
                depth = max(0, depth-1)
        stripped = ''.join(line.visible for line in lines).lstrip()
        standard_guard = re.match(r'#\s*ifndef\s+(\w+)\s*\n\s*#\s*define\s+\1\b', stripped)
        alternate_guard = re.match(
            r'#\s*if\s*!\s*defined\s*(?:\(\s*(\w+)\s*\)|(\w+))\s*\n'
            r'\s*#\s*define\s+(\w+)\b', stripped)
        guarded = bool(standard_guard or (alternate_guard and
                       (alternate_guard[1] or alternate_guard[2]) == alternate_guard[3]))
        self._parsed[path] = lines, once, guarded
        return self._parsed[path]

    def resolve_include(self, parent, name, quoted=True):
        key = parent, name, quoted
        if key in self._resolved:
            return self._resolved[key]
        if '\\' in name or PurePosixPath(name).is_absolute():
            self._resolved[key] = None
            return None
        candidates = []
        if quoted:
            candidates.append(PurePosixPath(parent).parent / name)
        candidates.append(PurePosixPath(name))
        if name.startswith('atcoder/'):
            candidates.append(PurePosixPath('ac-library') / name)
        for candidate in candidates:
            # Resolve dot components without resolving filesystem symlinks.
            parts = []
            for part in candidate.parts:
                if part == '..':
                    if not parts:
                        break
                    parts.pop()
                elif part != '.':
                    parts.append(part)
            else:
                path = '/'.join(parts)
                if path in self.allowed:
                    self.checked_path(path)
                    self._resolved[key] = path
                    return path
        self._resolved[key] = None
        return None

    def direct_dependencies(self, path):
        result = []
        for line in self.parsed_source(path)[0]:
            match = include_match(line)
            if match:
                resolved = self.resolve_include(path, match[2], match[1] == '"')
                if resolved and resolved not in result:
                    result.append(resolved)
        return result

    def bundle(self, path, *, keep_system_includes=False):
        """Expand published dependencies and, by default, remove every include.

        keep_system_includes=True preserves standard and unresolved directives,
        matching the former standalone output. required_includes lists those
        unexpanded directives in both modes, normalized and deduplicated.
        Neither mode evaluates #if.
        """
        dependencies, unresolved, required_includes, active = [], [], [], []

        def require_include(directive):
            if directive not in required_includes:
                required_includes.append(directive)

        def expand(current):
            lines, once, guarded = self.parsed_source(current)
            if current in active:
                if once or guarded:
                    return ''
                raise BundleError('Unguarded include cycle: ' + ' -> '.join([*active, current]))
            active.append(current)
            result = []
            guard = 'CP_LIBRARY_BUNDLE_' + hashlib.sha256(current.encode()).hexdigest().upper()
            if once:
                result += [f'#ifndef {guard}\n#define {guard}\n']
            result.append(f'#line 1 "{current}"\n')
            for line in lines:
                if line.directive and PRAGMA_ONCE.fullmatch(line.visible.rstrip('\r\n')):
                    finish = re.search(r'once\b', line.visible).end()
                    result.append(remove_directive(line, finish))
                    continue
                match = include_match(line)
                if not match:
                    directive = DIRECTIVE.match(line.visible) if line.directive else None
                    if directive and directive[1] == 'include':
                        operand = line.visible[directive.end():].strip()
                        require_include('#include'+(' '+operand if operand else ''))
                        label = f'{current}: {operand} (macro or unsupported include)'
                        if label not in unresolved:
                            unresolved.append(label)
                        if not keep_system_includes:
                            result.append(remove_directive(line, len(line.visible.rstrip())))
                            continue
                    result.append(line.original if line.original.endswith('\n') else line.original+'\n')
                    continue
                child = self.resolve_include(current, match[2], match[1] == '"')
                if child:
                    if match[4].strip():
                        raise BundleError(f'Unexpected tokens after include: {current}:{line.number}')
                    if child not in dependencies:
                        dependencies.append(child)
                    start = line.visible.index('#')
                    finish = match.end(3)
                    # Keep comments before/after the directive, including a
                    # trailing block comment that continues onto later lines.
                    prefix = line.original[:line.offsets[start]]
                    suffix = line.original[line.offsets[finish]:]
                    suffix_number = line.number+line.original[:line.offsets[finish]].count('\n')
                    if not suffix.endswith('\n'):
                        suffix += '\n'
                    result += [prefix+'\n', expand(child),
                               f'#line {suffix_number} "{current}"\n', suffix]
                else:
                    require_include(f'#include {match[1]}{match[2]}{match[3]}')
                    if keep_system_includes:
                        result.append(line.original if line.original.endswith('\n') else line.original+'\n')
                    else:
                        result.append(remove_directive(line, len(line.visible.rstrip())))
                    if match[1] == '"':
                        label = f'{current}: {match[2]}'
                        if label not in unresolved:
                            unresolved.append(label)
            if once:
                result.append(f'#endif // {guard}\n')
            active.pop()
            return ''.join(result)

        # Expand guarded files at each occurrence. A textual global "seen" set
        # incorrectly deletes an include after its first occurrence in #if 0.
        # Guardless macro_push/pop helpers must also execute on every inclusion.
        code = expand(path)
        if not keep_system_includes:
            code = '// Read the required standard headers before this bundle.\n'+code
        return Bundle(code, [p for p in dependencies if p != path], unresolved, required_includes)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source', help='Published path, e.g. geometry/voronoi.hpp')
    parser.add_argument('-o', '--output', type=Path)
    parser.add_argument('--keep-system-includes', action='store_true',
                        help='Keep standard and unresolved include directives (legacy standalone mode).')
    args = parser.parse_args()
    try:
        result = Bundler().bundle(args.source, keep_system_includes=args.keep_system_includes)
    except BundleError as error:
        parser.error(str(error))
    if args.output:
        args.output.write_text(result.code, encoding='utf-8')
    else:
        print(result.code, end='')
    if result.unresolved:
        import sys
        print('Unresolved local includes: ' + ', '.join(result.unresolved), file=sys.stderr)


if __name__ == '__main__':
    main()
