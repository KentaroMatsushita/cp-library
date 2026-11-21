#!/usr/bin/env python3
"""Compile and execute flattened headers, including lexical/privacy fixtures."""
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

from bundle import BundleError, Bundler
from library import ROOT, SUPPORT_FILES, sources


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def compile_run(directory, name, code, input_text=''):
    source = directory / (name+'.cpp')
    binary = directory / name
    source.write_text(code, encoding='utf-8')
    # No include path to the repository: flattened local dependencies must stand alone.
    subprocess.run([os.environ.get('CXX', 'g++'), '-std=c++17', '-O1', '-w',
                    str(source), '-o', str(binary)], check=True, timeout=120)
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
        'once.hpp': '#pragma once\ninline int answer(){return 42;}\n',
        'cycle.cpp': '#include "first.hpp"\nint main(){return first()+second()!=42;}\n',
        'first.hpp': '#ifndef FIRST_GUARD\n#define FIRST_GUARD\n#include "second.hpp"\n'
                     'inline int first(){return 20;}\n#endif\n',
        'second.hpp': '#if !defined(SECOND_GUARD)\n#define SECOND_GUARD\n#include "first.hpp"\n'
                      'inline int second(){return 22;}\n#endif\n',
        'loop.hpp': '#include "loop.hpp"\n',
        'push.hpp': '#pragma push_macro("KEEP")\n#undef KEEP\n#define KEEP 7\n',
        'pop.hpp': '#pragma pop_macro("KEEP")\n',
        'alpha.hpp': '#pragma once\n#include "push.hpp"\nconstexpr int alpha=KEEP;\n#include "pop.hpp"\n',
        'beta.hpp': '#pragma once\n#include "push.hpp"\nconstexpr int beta=KEEP;\n#include "pop.hpp"\n',
        'helpers.cpp': '#define KEEP 9\n#include "alpha.hpp"\n#include "beta.hpp"\n'
                       'static_assert(alpha==7 && beta==7 && KEEP==9);\nint main(){}\n',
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
    }
    for name, content in files.items():
        (root/name).write_text(content, encoding='utf-8')
    private_text = 'SECRET_SENTINEL_DO_NOT_EMBED_624157'
    (root/'secret.hpp').write_text(private_text, encoding='utf-8')
    bundler = Bundler(root, files)
    for name in ('conditional', 'cycle', 'helpers', 'lexical', 'comments', 'angle', 'digits'):
        result = bundler.bundle(name+'.cpp')
        require(not result.unresolved, name+': '+str(result.unresolved))
        if name == 'lexical':
            require('trap.hpp' not in result.dependencies, 'Expanded include in comment/raw string')
        compile_run(directory, name, result.code)
    require(bundler.direct_dependencies('lexical.cpp') == [], 'False direct dependency')
    expect_error(lambda: bundler.bundle('loop.hpp'), 'Unguarded include cycle')
    expect_error(lambda: bundler.bundle('conditional_pragma.hpp'), 'Conditional #pragma once')
    private = bundler.bundle('private.cpp')
    require(private_text not in private.code and private.unresolved, 'Private include was embedded')
    require('secret.hpp' not in private.dependencies, 'Private source became a dependency')
    expect_error(lambda: bundler.bundle('secret.hpp'), 'Not a published source')
    macro = bundler.bundle('macro.cpp')
    require(macro.unresolved and '(macro or unsupported include)' in macro.unresolved[0],
            'Macro include must be reported')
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
    (root/'once.hpp').write_text('#error CACHED_HEADER_WAS_RE_READ\n', encoding='utf-8')
    require(bundler.bundle('conditional.cpp').code == first.code, 'Source snapshot cache missed')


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
    combined = '''#include "my_template.hpp"
#include "geometry/geometry.hpp"
#include "geometry/minimum_enclosing_circle.hpp"
#include "geometry/maximum_inscribed_circle.hpp"
#include "data_structure/kd_tree.hpp"
using namespace cp_geometry;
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
}
'''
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
    bundler = Bundler(root, allowed | {'combined.cpp', 'modular.cpp'})
    for name in ('combined', 'modular'):
        result = bundler.bundle(name+'.cpp')
        require(not result.unresolved, name+': '+str(result.unresolved))
        compile_run(directory, name, result.code, '7\n' if name == 'combined' else '')
    # Every published source must at least generate without an unsupported
    # pragma/cycle error. Some legacy snippets intentionally remain unbuildable.
    for name in sources():
        bundler.bundle(name)


def main():
    with tempfile.TemporaryDirectory(prefix='cp-bundle-') as temporary:
        directory = Path(temporary)
        fixtures(directory)
        real_library(directory)
    print('Bundle verification passed: lexical/conditional/cycle/macro/privacy fixtures and actual C++17 programs.')


if __name__ == '__main__':
    main()
