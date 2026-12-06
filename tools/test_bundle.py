#!/usr/bin/env python3
"""Compile and execute flattened headers, including lexical/privacy fixtures."""
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

from bundle import BundleError, Bundler, DIRECTIVE, include_match, source_lines
from library import ROOT, SUPPORT_FILES, sources


def require(condition, message):
    if not condition:
        raise AssertionError(message)


CALLER_HEADERS = '#include <bits/stdc++.h>\n#include <immintrin.h>\n'


def include_directives(code):
    """Find real preprocessor includes, ignoring comments and string literals."""
    result = []
    for line in source_lines(code):
        directive = DIRECTIVE.match(line.visible) if line.directive else None
        if directive and directive[1] == 'include':
            result.append((line.number, line.visible.strip()))
    return result


def require_include_free(result, label):
    require(not include_directives(result.code),
            label + ': actual include directives remain: ' + str(include_directives(result.code)))
    require(len(result.required_includes) == len(set(result.required_includes)),
            label + ': required includes contain duplicates')


def require_clean_bundle(result, label):
    require('CP_LIBRARY_BUNDLE_' not in result.code,
            label + ': generated hash guards remain in the bundle')
    has_line_marker = False
    for line in source_lines(result.code):
        if not line.directive:
            continue
        directive = DIRECTIVE.match(line.visible)
        has_line_marker = has_line_marker or bool(directive and directive[1] == 'line')
        require(not re.match(r'^\s*#\s*pragma\s+(?:push_macro|pop_macro)\b', line.visible),
                label + ': macro push/pop scaffolding remains in the bundle')
        require(not re.match(r'^\s*#\s*pragma\s+once\s*$', line.visible.rstrip()),
                label + ': an embedded pragma-once directive remains')
        match = include_match(line)
        if match and match[1] == '"':
            normalized = '#include '+match[1]+match[2]+match[3]
            require(normalized in result.required_includes,
                    label + ': a resolved local include was left unexpanded')
    require(has_line_marker, label + ': source-location markers were removed')


def modes(bundler, source):
    """Keep reporting and dependencies identical while changing include emission."""
    compose = bundler.bundle if isinstance(source, str) else bundler.bundle_many
    label = source if isinstance(source, str) else ', '.join(source)
    default = compose(source)
    explicit_default = compose(source, keep_system_includes=True)
    include_free = compose(source, keep_system_includes=False)
    require(default.code == explicit_default.code,
            label + ': the default mode did not retain external headers')
    require_clean_bundle(default, label)
    require_clean_bundle(include_free, label)
    require_include_free(include_free, label)
    require(default.required_includes == include_free.required_includes,
            label + ': mode changed required includes')
    require(default.dependencies == include_free.dependencies,
            label + ': mode changed local dependencies')
    require(default.unresolved == include_free.unresolved,
            label + ': mode changed unresolved reporting')
    headers=CALLER_HEADERS
    for include in include_free.required_includes:
        if '<boost/' in include or '<quadmath.h>' in include:
            headers+=include+'\n'
    return (('standard', default, ''), ('include_free', include_free, headers))


def compile_run(directory, name, code, input_text='', *, quadmath=True):
    source = directory / (name+'.cpp')
    binary = directory / name
    source.write_text(code, encoding='utf-8')
    # No include path to the repository: flattened local dependencies must stand alone.
    command = [os.environ.get('CXX', 'g++'), '-std='+os.environ.get('CXXSTD','c++20'), '-O1', '-w',
               str(source), '-o', str(binary)]
    if quadmath:
        command.append('-lquadmath')
    subprocess.run(command, check=True, timeout=120)
    subprocess.run([str(binary)], input=input_text, text=True, check=True, timeout=30)


def expect_error(function, fragment):
    try:
        function()
    except BundleError as error:
        require(fragment in str(error), str(error))
    else:
        raise AssertionError('Expected BundleError: '+fragment)


def fixtures(directory):
    root = directory / 'fixture'
    root.mkdir()
    files = {
        'conditional.cpp': '#if 0\n#include "once.hpp"\n#endif\n#include "once.hpp"\n'
                           '#include "once.hpp"\nint main(){return answer()!=42;}\n',
        'conditional_true.cpp': '#if 1\n#include "once.hpp"\n#else\n#include "once.hpp"\n'
                                '#endif\n#include "once.hpp"\nint main(){return answer()!=42;}\n',
        'conditional_branches.cpp': '#if USE_FIRST\n#include "once.hpp"\n#else\n'
                                    '#include "once.hpp"\n#endif\n#include "once.hpp"\n'
                                    'int main(){return answer()!=42;}\n',
        'conditional_guarded.cpp': '#if USE_FIRST\n#include "first.hpp"\n#endif\n'
                                   '#include "first.hpp"\nint main(){return first()+second()!=42;}\n',
        'conditional_ambiguous.cpp': '#if USE_FIRST\n#include "once.hpp"\n#endif\n'
                                     '#include "once.hpp"\nint main(){return answer()!=42;}\n',
        'once.hpp': '#pragma once\nstatic_assert(__LINE__==2);\ninline int answer(){return 42;}\n',
        'cycle.cpp': '#include "first.hpp"\nint main(){return first()+second()!=42;}\n',
        'first.hpp': '#ifndef FIRST_GUARD\n#define FIRST_GUARD\n#include "second.hpp"\n'
                     'inline int first(){return 20;}\n#endif\n',
        'second.hpp': '#if !defined(SECOND_GUARD)\n#define SECOND_GUARD\n#include "first.hpp"\n'
                      'inline int second(){return 22;}\n#endif\n',
        'loop.hpp': '#include "loop.hpp"\n',
        'alpha.hpp': '#pragma once\nconstexpr int alpha=7;\n',
        'beta.hpp': '#pragma once\nconstexpr int beta=7;\n',
        'diamond.hpp': '#pragma once\n#include "once.hpp"\n#include "alpha.hpp"\n',
        'once_diamond.cpp': '#include "once.hpp"\n#include "diamond.hpp"\n'
                            '#include "once.hpp"\n#include "diamond.hpp"\n'
                            'int main(){return answer()!=42 || alpha!=7;}\n',
        'repeat.hpp': 'ITEM(7)\n',
        'guardless.cpp': '#define ITEM(value) constexpr int first=value;\n'
                         '#include "repeat.hpp"\n#undef ITEM\n'
                         '#define ITEM(value) constexpr int second=value;\n'
                         '#include "repeat.hpp"\n#undef ITEM\n'
                         'int main(){return first+second!=14;}\n',
        'lexical.cpp': '#include <string>\n/*\n#include "trap.hpp"\n#pragma once\n*/\n'
                       'const char* text=R"tag(\n#include "trap.hpp"\n#pragma once\n)tag";\n'
                       '// ignored include continued with a splice \\\n#include "trap.hpp"\n'
                       'int main(){return std::string(text)!="\\n#include \\"trap.hpp\\"\\n#pragma once\\n";}\n',
        'digits.cpp': "constexpr int first=1'000;\n#include \"once.hpp\"\n"
                      "constexpr int second=1'000'007;\n#include \"alpha.hpp\"\n"
                      "constexpr char letter='a';\n#include \"beta.hpp\"\n"
                      'int main(){return answer()!=42 || alpha!=7 || beta!=7 || letter!=97;}\n',
        'trap.hpp': '/* closes a surrounding comment */\n#error TRAP_MUST_NOT_BE_INCLUDED\n',
        'comments.cpp': '/* prefix starts\nends */ #include \\\n"once.hpp" /* suffix starts\n'
                        'and ends */\nstatic_assert(__LINE__==5);\nint main(){return answer()!=42;}\n',
        'angle.cpp': '#include <once.hpp>\nint main(){return answer()!=42;}\n',
        'conditional_pragma.hpp': '#if 0\n#pragma once\n#endif\ninline int ignored() {return 1;}\n',
        'private.cpp': '#include "secret.hpp"\nint main(){}\n',
        'macro.cpp': '#define HEADER "once.hpp"\n#include HEADER\nint main(){}\n',
        'macro_system.cpp': '#define SYSTEM_HEADER <vector>\n#include SYSTEM_HEADER\n'
                            'int main(){std::vector<int> values{1,2};return values.size()!=2;}\n',
        'system.cpp': '# include   <vector>\n#include <vector>\n#include <string>\n'
                      'int main(){std::vector<std::string> values{"a","b"};return values.size()!=2;}\n',
        'system_comments.cpp': '/* system-prefix begins\nends */ # include \\\n<vector> /* system-suffix begins\n'
                               'and ends */\nstatic_assert(__LINE__==5);\n'
                               'int main(){std::vector<int> values{1,2};return values.size()!=2;}\n',
        'macro_comments.cpp': '#define SYSTEM_HEADER <vector>\n/* macro-prefix */ # include \\\nSYSTEM_HEADER /* macro-suffix begins\n'
                              'and ends */\nstatic_assert(__LINE__==5);\n'
                              'int main(){std::vector<int> values{1,2};return values.size()!=2;}\n',
        'ordinary_string.cpp': '#include <string>\n'
                               'const char* text="#include \\"trap.hpp\\"";\n'
                               'int main(){return std::string(text)!="#include \\"trap.hpp\\"";}\n',
        'system_eof.hpp': '#pragma once\n#include <vector> // system EOF comment',
        'private_eof.hpp': '#include "secret.hpp" // private EOF comment',
        'macro_eof.hpp': '#define HEADER "secret.hpp"\n#include HEADER // macro EOF comment',
        'partial.hpp': '#if USE_FIRST\n#include "once.hpp"\n#endif\n',
        'partial_guarded.hpp': '#if USE_FIRST\n#include "first.hpp"\n#endif\n',
        'define_first.hpp': '#define ITEM(value) constexpr int first=value;\n',
        'define_second.hpp': '#undef ITEM\n#define ITEM(value) constexpr int second=value;\n',
    }
    for name, content in files.items():
        (root/name).write_text(content, encoding='utf-8')
    private_text = 'SECRET_SENTINEL_DO_NOT_EMBED_624157'
    (root/'secret.hpp').write_text(private_text, encoding='utf-8')
    bundler = Bundler(root, files)
    runnable = ('conditional', 'conditional_true', 'cycle', 'once_diamond', 'guardless', 'lexical', 'comments', 'angle',
                'digits', 'system', 'system_comments', 'ordinary_string')
    for name in runnable:
        for mode, result, prelude in modes(bundler, name+'.cpp'):
            require(not result.unresolved, name+': '+str(result.unresolved))
            if name in ('lexical', 'ordinary_string'):
                require('trap.hpp' not in result.dependencies,
                        'Expanded include in comment/string literal')
            if name == 'lexical':
                require(result.code.count('#include "trap.hpp"') == 3,
                        'Changed false includes in block/raw/continued comments')
                require(result.code.count('#pragma once') == files['lexical.cpp'].count('#pragma once'),
                        'Changed false pragmas in block comments or raw strings')
                require('/*\n#include "trap.hpp"\n#pragma once\n*/' in result.code,
                        'Changed multiline block comment contents')
                require('R"tag(\n#include "trap.hpp"\n#pragma once\n)tag"' in result.code,
                        'Changed raw string contents')
            if name == 'once_diamond':
                require(result.code.count('inline int answer()') == 1,
                        'A pragma-once dependency was expanded more than once')
                require(result.code.count('constexpr int alpha=7;') == 1,
                        'The diamond dependency was expanded more than once')
            if name == 'guardless':
                require(result.code.count('ITEM(7)') == 2,
                        'An intentionally guardless include was incorrectly deduplicated')
            compile_run(directory, name+'_'+mode, prelude+result.code)
    for name in ('conditional_branches', 'conditional_guarded'):
        for mode, result, prelude in modes(bundler, name+'.cpp'):
            require(not result.unresolved, name+': '+str(result.unresolved))
            for feature in (0, 1):
                compile_run(directory, name+'_'+mode+'_'+str(feature),
                            '#define USE_FIRST '+str(feature)+'\n'+prelude+result.code)
    for keep in (True, False):
        expect_error(lambda: bundler.bundle('conditional_ambiguous.cpp', keep_system_includes=keep),
                     'once.hpp')
    system = bundler.bundle('system.cpp')
    require(system.required_includes == ['#include <vector>', '#include <string>'],
            'Required system includes were not normalized/deduplicated in source order')
    require(bundler.bundle('conditional.cpp').required_includes == [],
            'An expanded local dependency was reported as an external include')
    require(include_directives(bundler.bundle('system.cpp').code),
            'The default mode removed system headers')
    require(bundler.direct_dependencies('lexical.cpp') == [], 'False direct dependency')
    expect_error(lambda: bundler.bundle('loop.hpp'), 'Unguarded include cycle')
    expect_error(lambda: bundler.bundle('conditional_pragma.hpp'), 'Conditional #pragma once')
    for _, private, _ in modes(bundler, 'private.cpp'):
        require(private_text not in private.code and private.unresolved,
                'Private include was embedded or not reported')
        require('secret.hpp' not in private.dependencies, 'Private source became a dependency')
        require(private.required_includes == ['#include "secret.hpp"'],
                'Unknown quoted include missing from required metadata')
    compile_run(directory, 'private_removed', CALLER_HEADERS+
                bundler.bundle('private.cpp', keep_system_includes=False).code)
    expect_error(lambda: bundler.bundle('secret.hpp'), 'Not a published source')
    expect_error(lambda: bundler.bundle_many(['once.hpp', 'secret.hpp']), 'Not a published source')
    expect_error(lambda: bundler.bundle_many([]), 'at least one')
    expect_error(lambda: bundler.bundle_many('once.hpp'), 'sequence')
    multi_cases = (
        (['diamond.hpp', 'once.hpp', 'beta.hpp', 'diamond.hpp'],
         'int main(){return answer()!=42 || alpha!=7 || beta!=7;}\n'),
        (['once.hpp', 'diamond.hpp'], 'int main(){return answer()!=42 || alpha!=7;}\n'),
        (['define_first.hpp', 'repeat.hpp', 'define_second.hpp', 'repeat.hpp'],
         'int main(){return first+second!=14;}\n'),
        (['system_eof.hpp', 'once.hpp'], 'int main(){std::vector<int> v;return answer()!=42 || !v.empty();}\n'),
    )
    for index, (entries, main) in enumerate(multi_cases):
        for mode, result, prelude in modes(bundler, entries):
            require(not set(entries).intersection(result.dependencies), 'Selected roots reported as dependencies')
            if index == 0:
                require(result.dependencies == ['alpha.hpp'], 'Multi-entry dependency order/roots changed')
                require(result.code.count('inline int answer()') == 1, 'Shared dependency was expanded twice')
            if index == 2:
                require(result.code.count('ITEM(7)') == 2, 'Guardless root was incorrectly deduplicated')
            compile_run(directory, 'multi_'+str(index)+'_'+mode, prelude+result.code+main)
    for keep in (True, False):
        expect_error(lambda: bundler.bundle_many(['partial.hpp', 'once.hpp'], keep_system_includes=keep),
                     'Conditional pragma-once')
        for entries, main in ((['once.hpp', 'partial.hpp'], 'int main(){return answer()!=42;}\n'),
                              (['partial_guarded.hpp', 'first.hpp'], 'int main(){return first()+second()!=42;}\n'),
                              (['conditional_branches.cpp', 'once.hpp'], '')):
            result = bundler.bundle_many(entries, keep_system_includes=keep)
            for feature in (0, 1):
                compile_run(directory, 'multi_conditional_'+str(len(main))+'_'+str(keep)+'_'+str(feature),
                            '#define USE_FIRST '+str(feature)+'\n'+result.code+main)
        repeated = bundler.bundle_many(['private_eof.hpp', 'private_eof.hpp'], keep_system_includes=keep)
        require(repeated.required_includes == ['#include "secret.hpp"'], 'Repeated external include metadata')
        require(len(repeated.unresolved) == 1 and private_text not in repeated.code,
                'Repeated unresolved metadata/privacy changed')
        require(bundler.bundle('once.hpp', keep_system_includes=keep) ==
                bundler.bundle_many(['once.hpp'], keep_system_includes=keep), 'Single-entry API changed')
    for name in ('macro', 'macro_system', 'macro_comments'):
        for mode, macro, prelude in modes(bundler, name+'.cpp'):
            require(macro.unresolved and '(macro or unsupported include)' in macro.unresolved[0],
                    'Macro include must be reported')
            expected = '#include HEADER' if name == 'macro' else '#include SYSTEM_HEADER'
            require(macro.required_includes == [expected],
                    'Macro include missing or incorrectly normalized in required metadata')
            if name != 'macro' or mode == 'include_free':
                compile_run(directory, name+'_'+mode, prelude+macro.code)
    for name in ('system', 'private', 'macro'):
        for mode, result, prelude in modes(bundler, name+'_eof.hpp'):
            require('// '+name+' EOF comment' in result.code,
                    'Removed EOF comment beside an include directive')
            if name == 'system':
                compile_run(directory, 'eof_'+name+'_'+mode,
                            prelude+result.code+'\nint main(){std::vector<int> values;return !values.empty();}\n')
            elif mode == 'include_free':
                compile_run(directory, 'eof_'+name+'_'+mode,
                            prelude+result.code+'\nint main(){}\n')
    (directory/'outside.hpp').write_text(private_text, encoding='utf-8')
    escaped = Bundler(root, {'../outside.hpp'})
    expect_error(lambda: escaped.bundle('../outside.hpp'), 'escapes the library')
    for name, target in [('outside_link.hpp', directory/'outside.hpp'), ('inside_link.hpp', root/'once.hpp')]:
        link = root/name
        try:
            link.symlink_to(target)
        except (NotImplementedError, OSError):
            # Windows may disable symlink creation; the Linux CI checks both cases.
            continue
        linked = Bundler(root, {name})
        expect_error(lambda: linked.bundle(name), 'escapes' if name.startswith('outside') else 'Symlink')
    # Cache hits must not re-read or re-stat immutable sources in a build.
    first = bundler.bundle('conditional.cpp')
    include_free_first = bundler.bundle('conditional.cpp', keep_system_includes=False)
    (root/'once.hpp').write_text('#error CACHED_HEADER_WAS_RE_READ\n', encoding='utf-8')
    require(bundler.bundle('conditional.cpp').code == first.code, 'Source snapshot cache missed')
    require(bundler.bundle('conditional.cpp', keep_system_includes=False).code == include_free_first.code,
            'Include-free source snapshot cache missed')


def real_library(directory):
    # Copy only allowlisted files into an isolated fixture, then create a small
    # published entry. This tests actual sources without editing the repository.
    root = directory/'library'
    root.mkdir()
    allowed = set(sources()) | set(SUPPORT_FILES)
    for name in allowed:
        target = root/name
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(ROOT/name, target)
    entry_body = '''using namespace cp_geometry;
int main() {
    INT(value);
    assert(value == 7);
    auto disk=minimum_enclosing_circle({{0,0},{2,0},{0,2}});
    assert(disk && std::abs(disk->radius-std::sqrt(Real(2)))<1e-10L);
    auto inscribed=maximum_inscribed_circle({{0,0},{2,0},{2,2},{0,2}}, 1e-5L);
    assert(inscribed && std::abs(inscribed->radius-1)<1e-5L);
    cp_spatial::KDTree2D tree({{0,0},{3,4},{8,0}});
    auto neighbor=tree.nearest({2,3});
    assert(neighbor && neighbor->id==1);
    std::vector<Point> sites{{0,0},{1,0},{0,1}};
    std::size_t lines=0, left_sum=0;
    for_each_directed_line(sites,[&](std::size_t i,std::size_t j,std::size_t left) {
        assert(i!=j); ++lines; left_sum+=left;
    });
    assert(lines==6 && left_sum==3);
    std::size_t low_memory_lines=0;
    for_each_directed_line_low_memory(sites,[&](std::size_t,std::size_t,std::size_t) {
        ++low_memory_lines;
    });
    assert(low_memory_lines==6);
    std::size_t previous=0, sorted_lines=0;
    for_each_directed_line_by_left_count(sites,[&](std::size_t,std::size_t,std::size_t left) {
        assert(left>=previous); previous=left; ++sorted_lines;
    });
    assert(sorted_lines==6 && previous==1);

    // One body checks both generated modes and the raw-template paste workflow.
    using Q=Rational;
    using RP=RationalPoint;
    using RH=RationalHalfPlane;
    const std::vector<RH> rectangle{{1,0,Q(1,3)},{-1,0,0},{0,1,Q(1,7)},{0,-1,0}};
    assert(half_plane_feasible(rectangle)==HalfPlaneFeasibility::POSITIVE_AREA);
    assert(half_plane_feasible(std::vector<RH>{{1,0,Q(1,3)},{-1,0,Q(-1,3)}})
           ==HalfPlaneFeasibility::DEGENERATE);
    assert(half_plane_feasible(std::vector<RH>{{1,0,0},{-1,0,Q(-1,3)}})
           ==HalfPlaneFeasibility::EMPTY);
    const auto exact_region=half_plane_intersection(rectangle);
    assert(exact_region.kind==RegionKind::POLYGON && polygon_area(exact_region.polygon)==Q(1,21));
    const std::vector<RP> rational_sites{{0,0},{Q(1,3),0},{0,Q(1,7)}};
    const auto exact_disk=minimum_enclosing_circle_squared(rational_sites);
    assert(exact_disk && exact_disk->center==RP(Q(1,6),Q(1,14)) && exact_disk->radius_squared==Q(29,882));
    CP_DECLARE_VEC2(int, values, 2, 3, 4);
    assert(values[1][2]==4 && CP_BIT_TEST(8|1,3)==1);
    struct SearchState { int value=0; } search_state;
    const auto beam=cp_search::beam_search<int,int>(search_state,{4,3},
        [](const SearchState& s,auto&& emit) {emit(1,s.value+1);emit(2,s.value+2);},
        [](SearchState& s,const int& move) {s.value+=move;},
        [](SearchState& s,const int& move) {s.value-=move;});
    assert(search_state.value==0 && beam.depth==3 && beam.score && *beam.score==6);
    cp_search::AnnealingOptions annealing_options;
    annealing_options.iteration_limit=3;
    annealing_options.goal=cp_search::AnnealingGoal::maximize;
    cp_search::SearchRandom search_random(42);
    const auto annealing=cp_search::simulated_annealing(search_state,0,
        [](const SearchState&,auto&) {return 1;},
        [](SearchState& s,int move) {s.value+=move;return move;},
        [](SearchState& s,int move) {s.value-=move;},annealing_options,search_random);
    assert(annealing.steps==3 && annealing.best_score==3 && search_state.value==3);
#if defined(__SIZEOF_FLOAT128__) && __has_include(<quadmath.h>)
    using F=__float128;
    const F gap=scalar_ldexp(F(1),-90);
    const PointT<F> precise{1+gap,0}, one{1,0};
    assert(precise.x!=one.x && norm2(precise-one)==gap*gap);
    const auto converted=point_cast<F>(RP(Q(1,3),Q(1,7)));
    assert(scalar_abs(converted.x-F(1)/3)<scalar_ldexp(F(1),-110));
#endif
}
'''
    pasted_headers = (
        'geometry/float/base.hpp',
        'geometry/float/algorithms.hpp',
        'geometry/float/delaunay.hpp',
        'geometry/float/power_diagram.hpp',
        'geometry/float/directed_line_enumeration.hpp',
        'geometry/integer/base.hpp',
        'geometry/integer/algorithms.hpp',
        'geometry/integer/delaunay.hpp',
        'geometry/integer/power_diagram.hpp',
        'geometry/integer/directed_line_enumeration.hpp',
        'data_structure/kd_tree.hpp',
        'heuristic/search.hpp',
    )
    combined = '#include "my_template.hpp"\n'
    combined += ''.join('#include "'+header+'"\n' for header in pasted_headers)
    combined += entry_body
    (root/'combined.cpp').write_text(combined, encoding='utf-8')
    modular = '''#include "my_template.hpp"
#include "modular/modint1.cpp"
int main() {
    modular::modint<17> x(5);
    assert((x*modular::modint<17>(4)).a==3);
    Poly a{1,2,3}, b{4,5};
    auto product=a*b;
    assert(product==Poly({4,13,22,15}));
}
'''
    (root/'modular.cpp').write_text(modular, encoding='utf-8')
    header_entry = ''.join('#include "'+header+'"\n' for header in pasted_headers)
    (root/'geometry_entry.hpp').write_text(header_entry, encoding='utf-8')
    bundler = Bundler(root, allowed | {'combined.cpp', 'modular.cpp', 'geometry_entry.hpp'})
    for name in ('combined', 'modular'):
        for mode, result, prelude in modes(bundler, name+'.cpp'):
            require(not result.unresolved, name+': '+str(result.unresolved))
            compile_run(directory, name+'_'+mode, prelude+result.code,
                        '7\n' if name == 'combined' else '')

    # Actual paste workflow: the unchanged user template is followed by ONE
    # generated bundle containing every requested component. Independent bundles
    # do not share generated guards and are not promised to concatenate safely.
    raw_template = (root/'my_template.hpp').read_text(encoding='utf-8-sig')
    require(include_directives(raw_template), 'The raw template lost its own standard includes')
    for mode, result, prelude in modes(bundler, 'geometry_entry.hpp'):
        require(not result.unresolved, 'Single geometry bundle: '+str(result.unresolved))
        # Include-free paste callers provide external Boost/quadmath headers too.
        pasted_program = raw_template+'\n'+prelude+result.code+'\n'+entry_body
        compile_run(directory, 'single_bundle_after_raw_template_'+mode, pasted_program, '7\n')

    # Multiple selected roots share preprocessing state. The ordinary floating
    # include-free workflow must need neither quadmath.h nor a quadmath link.
    selected = ['geometry/float/base.hpp', 'geometry/float/directed_line_enumeration.hpp']
    ordinary_body = '''using namespace cp_geometry;
int main() {
    const std::vector<HalfPlane> constraints{{1,0,2},{-1,0,0},{0,1,3},{0,-1,0}};
    const auto region=half_plane_intersection(constraints);
    assert(region.kind==RegionKind::POLYGON && polygon_area(region.polygon)==6);
    const std::vector<Point> points{{0,0},{1,0},{0,1}};
    std::size_t count=0,sum=0;
    for_each_directed_line(points,[&](std::size_t,std::size_t,std::size_t left){++count;sum+=left;});
    assert(count==6 && sum==3);
}
'''
    for keep in (True, False):
        result = bundler.bundle_many(selected, keep_system_includes=keep)
        require(not result.unresolved, 'Multiple real roots: '+str(result.unresolved))
        require(result.code.count('#line 1 "geometry/float/base.hpp"\n') == 1,
                'Overlapping roots expanded base twice')
        prefix = '#include <cassert>\n' if keep else '#include <bits/stdc++.h>\n'
        compile_run(directory, 'multi_normal_'+str(keep), prefix+result.code+ordinary_body,
                    quadmath=False)
        compile_run(directory, 'multi_after_raw_template_'+str(keep),
                    raw_template+'\n'+result.code+ordinary_body, quadmath=False)
        combined = bundler.bundle_many(['my_template.hpp', *selected], keep_system_includes=keep)
        compile_run(directory, 'multi_with_template_root_'+str(keep),
                    ('' if keep else CALLER_HEADERS)+combined.code+ordinary_body, quadmath=False)

    fixed_rationals(directory, bundler, raw_template)

    # Every published source must at least generate without an unsupported
    # pragma/cycle error. Some legacy snippets intentionally remain unbuildable.
    for name in sources():
        modes(bundler, name)


def fixed_rationals(directory, bundler, raw_template):
    """Fixed integer backends compose with geometry without Boost or quadmath."""
    entries = ['fraction/rational_base.hpp', 'geometry/float/base.hpp',
               'geometry/float/directed_line_enumeration.hpp']
    body = '''using namespace cp_geometry;
template<class Q> void check_fixed_rational() {
    using P=PointT<Q>;
    using H=HalfPlaneT<Q>;
    const std::vector<H> rectangle{{1,0,Q(1,3)},{-1,0,0},{0,1,Q(1,7)},{0,-1,0}};
    const auto region=half_plane_intersection(rectangle);
    static_assert(std::is_same_v<decltype(polygon_area(region.polygon)),Q>);
    assert(region.kind==RegionKind::POLYGON && polygon_area(region.polygon)==Q(1,21));
    assert(half_plane_feasible(rectangle)==HalfPlaneFeasibility::POSITIVE_AREA);
    assert(half_plane_feasible(std::vector<H>{{1,0,Q(1,3)},{-1,0,Q(-1,3)}})
           ==HalfPlaneFeasibility::DEGENERATE);
    assert(half_plane_feasible(std::vector<H>{{1,0,0},{-1,0,Q(-1,3)}})
           ==HalfPlaneFeasibility::EMPTY);
    const std::vector<P> points{{0,0},{Q(1,3),0},{0,Q(1,7)}};
    std::size_t count=0,sum=0;
    for_each_directed_line(points,[&](std::size_t from,std::size_t to,std::size_t left) {
        std::size_t expected=0;
        for(const auto& point:points) expected+=cross(points[to]-points[from],point-points[from])>0;
        assert(left==expected); ++count; sum+=left;
    });
    assert(count==6 && sum==3);
    const auto triangulation=delaunay_triangulation(points);
    assert(triangulation.triangles.size()==1 && triangulation.edges.size()==3);
}
int main() {
    check_fixed_rational<cp_arithmetic::Rational64>();
    check_fixed_rational<cp_arithmetic::RationalT<int>>();
#if defined(__SIZEOF_INT128__)
    check_fixed_rational<cp_arithmetic::Rational128>();
#endif
#ifdef INT
    INT(value); assert(value==7);
#endif
}
'''
    for keep in (True, False):
        result = bundler.bundle_many(entries, keep_system_includes=keep)
        require(not result.unresolved, 'Fixed rational composition has unresolved includes')
        require(not any('<boost/' in include for include in result.required_includes),
                'Fixed rational composition depends on Boost')
        require(result.code.count('#line 1 "fraction/rational_base.hpp"\n') == 1,
                'Fixed rational source was expanded more than once')
        for template in (False, True):
            prefix = raw_template+'\n' if template else '#include <bits/stdc++.h>\n'
            compile_run(directory, 'fixed_rational_'+str(keep)+'_'+str(template),
                        prefix+result.code+body, '7\n', quadmath=False)


def command_line(directory):
    """The CLI defaults to a standard-header bundle; include-free is explicit."""
    bundler = Bundler()
    for entries in (['geometry/float/base.hpp'],
                    ['geometry/float/base.hpp', 'geometry/float/directed_line_enumeration.hpp'],
                    ['geometry/float/base.hpp', 'geometry/float/base.hpp', 'geometry/float/base.hpp']):
        for keep in (True, False):
            command = [sys.executable, str(ROOT/'tools/bundle.py'), *entries]
            if not keep:
                command.append('--no-system-includes')
            completed = subprocess.run(command, text=True, capture_output=True, check=True,
                                       timeout=120)
            expected = bundler.bundle_many(entries, keep_system_includes=keep)
            require(completed.stdout == expected.code, 'CLI and API bundle modes differ')
            if keep:
                require(include_directives(completed.stdout), 'CLI default removed standard includes')
            else:
                require_include_free(expected, 'CLI include-free mode')
            require_clean_bundle(expected, 'CLI bundle')
            output = directory/('cli_retained.hpp' if keep else 'cli_pasted.hpp')
            file_command = command+['--output', str(output)]
            subprocess.run(file_command, text=True, capture_output=True, check=True, timeout=120)
            require(output.read_text(encoding='utf-8') == expected.code,
                    'CLI output file differs from stdout/API mode')
    explicit = subprocess.run(
        [sys.executable, str(ROOT/'tools/bundle.py'), 'geometry/float/base.hpp', '--keep-system-includes'],
        text=True, capture_output=True, check=True, timeout=120)
    require(explicit.stdout == bundler.bundle('geometry/float/base.hpp').code,
            'The explicit compatibility flag differs from the new default')


def submissions(directory):
    """Explicit private mains stay local; only allowlisted dependencies expand."""
    from bundle_submission import SubmissionBundler
    private = directory/'private-main'
    private.mkdir()
    main_path = private/'a.cpp'
    source_paths = sources()
    body = '''using namespace cp_geometry;
int main() {
    const std::vector<HalfPlane> constraints{{1,0,2},{-1,0,0},{0,1,3},{0,-1,0}};
    const auto region=half_plane_intersection(constraints);
    assert(region.kind==RegionKind::POLYGON && polygon_area(region.polygon)==6);
    std::size_t count=0,sum=0;
    for_each_directed_line(std::vector<Point>{{0,0},{1,0},{0,1}},
        [&](std::size_t,std::size_t,std::size_t left){++count;sum+=left;});
    assert(count==6 && sum==3);
}
'''
    for template in (False, True):
        original = ('#include "my_template.hpp"\n' if template else '#include <cassert>\n')
        original += '#include "geometry/float/base.hpp"\n#include "geometry/float/directed_line_enumeration.hpp"\n'+body
        main_path.write_text(original, encoding='utf-8')
        expected = SubmissionBundler(main_path).submission()
        command = [sys.executable, str(ROOT/'tools/bundle_submission.py'), str(main_path)]
        completed = subprocess.run(command, cwd=private, text=True, capture_output=True,
                                   check=True, timeout=120)
        require(completed.stdout == expected.code, 'Submission stdout/API differ')
        require_clean_bundle(expected, 'Private submission main')
        require(expected.code.count('#line 1 "geometry/float/base.hpp"\n') == 1,
                'Submission main duplicated shared dependencies')
        require(str(main_path) not in expected.code, 'Submission exposed its absolute private path')
        output = private/'submission.cpp'
        subprocess.run(command+['-o', str(output)], cwd=private, text=True,
                       capture_output=True, check=True, timeout=120)
        require(output.read_text(encoding='utf-8') == completed.stdout,
                'Submission output file differs from stdout')
        compile_run(directory, 'submission_'+str(template), completed.stdout, quadmath=False)
        require(main_path.read_text(encoding='utf-8') == original, 'Submission changed the private main')
        rejected = subprocess.run(command+['-o', str(main_path)], text=True,
                                  capture_output=True, timeout=120)
        require(rejected.returncode and 'Output must differ' in rejected.stderr,
                'Submission overwrote its input main')
        require(main_path.read_text(encoding='utf-8') == original, 'Same-path rejection changed input')
    alias = private/'main-hardlink.cpp'
    try:
        os.link(main_path, alias)
    except (NotImplementedError, OSError):
        pass
    else:
        rejected = subprocess.run(command+['-o', str(alias)], text=True,
                                  capture_output=True, timeout=120)
        require(rejected.returncode and 'Output must differ' in rejected.stderr,
                'Submission overwrote its input through a hard link')
        require(main_path.read_text(encoding='utf-8') == original, 'Hard-link rejection changed input')

    secret = 'PRIVATE_SUBMISSION_SENTINEL_502871'
    (private/'secret.hpp').write_text(secret, encoding='utf-8')
    main_path.write_text('#include "secret.hpp"\nint main(){}\n', encoding='utf-8')
    expect_error(lambda: SubmissionBundler(main_path).submission(), 'Unresolved local includes')
    blocked_output = private/'blocked.cpp'
    rejected = subprocess.run(command+['-o', str(blocked_output)], text=True,
                              capture_output=True, timeout=120)
    require(rejected.returncode and not rejected.stdout and not blocked_output.exists(),
            'Unknown private include produced a submission')
    blocked_output.write_text('KEEP_EXISTING_OUTPUT', encoding='utf-8')
    rejected = subprocess.run(command+['-o', str(blocked_output)], text=True,
                              capture_output=True, timeout=120)
    require(rejected.returncode and blocked_output.read_text(encoding='utf-8') == 'KEEP_EXISTING_OUTPUT',
            'Unknown private include changed existing output')
    require(secret not in rejected.stdout+rejected.stderr, 'Private include content leaked')
    require(sources() == source_paths and SubmissionBundler.ENTRY not in Bundler().allowed,
            'Private main expanded the site publication boundary')
    expect_error(lambda: Bundler().bundle(SubmissionBundler.ENTRY), 'Not a published source')


def main():
    with tempfile.TemporaryDirectory(prefix='cp-bundle-') as temporary:
        directory = Path(temporary)
        fixtures(directory)
        real_library(directory)
        command_line(directory)
        submissions(directory)
    print('Bundle verification passed: single/multiple roots, shared once/conditional/lexical/privacy '
          'fixtures, raw-template/fixed-rational composition, ordinary include-free without quadmath, CLI parity '
          'and private-main submissions.')


if __name__ == '__main__':
    main()
