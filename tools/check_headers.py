#!/usr/bin/env python3
"""Compile reusable components independently and link multiple clients."""
import os
from pathlib import Path
import subprocess
import tempfile

ROOT=Path(__file__).resolve().parents[1]
headers=['heuristic/search_common.hpp','heuristic/beam_search.hpp',
         'heuristic/simulated_annealing.hpp','heuristic/search.hpp',
         'fraction/rational_base.hpp','fraction/rational.hpp','geometry/integer/base.hpp',
         'geometry/float/base.hpp',
         'geometry/float/algorithms.hpp',
         'geometry/float/delaunay.hpp',
         'geometry/float/power_diagram.hpp',
         'geometry/float/directed_line_enumeration.hpp',
         'geometry/integer/algorithms.hpp',
         'geometry/integer/delaunay.hpp',
         'geometry/integer/power_diagram.hpp',
         'geometry/integer/directed_line_enumeration.hpp',
         'data_structure/kd_tree.hpp',
         '.vscode/geometry/geometry.hpp','.vscode/geometry/Points.cpp',
         'tree/HLD.cpp','tree/tree_compressing.cpp','tree/tree_util.hpp','data_structure/Wavelet_Matrix.cpp',
         'modular/modint1.cpp']
compiler=os.environ.get('CXX','g++')
flags=['-std='+os.environ.get('CXXSTD','c++20'),'-iquote',str(ROOT),'-Wall','-Wextra','-Wno-sign-compare']
with tempfile.TemporaryDirectory(prefix='cp-headers-') as folder:
    temporary=Path(folder)
    # Fixed-width rational arithmetic needs only the standard library, no Boost
    # or quadmath declarations and no additional link libraries.
    fixed=temporary/'fixed_rational'
    subprocess.run([compiler,*flags,'-DCP_RATIONAL_FIXED_ONLY',
                    str(ROOT/'verify/rational_type.test.cpp'),'-o',str(fixed)],check=True)
    subprocess.run([str(fixed)],check=True)
    for header in headers:
        source=temporary/'header.cpp'
        source.write_text(f'#include "{header}"\nint main() {{}}\n')
        subprocess.run([compiler,*flags,'-fsyntax-only',str(source)],check=True)
        print('Standalone:',header,flush=True)
    # Pre-included <cmath> wrappers may carry fast-math assumptions. The new
    # directed-line API must reject NaNs before any float-to-integer conversion.
    source=temporary/'directed_flags.cpp'
    source.write_text('''#include <cmath>
#include <limits>
#include "geometry/float/directed_line_enumeration.hpp"
int main() {
    bool rejected=false;
    try {
        std::vector<cp_geometry::Point> bad{{std::numeric_limits<long double>::quiet_NaN(),0}};
        cp_geometry::for_each_directed_line(bad,[](auto,auto,auto){});
    } catch(const std::invalid_argument&) { rejected=true; }
    if(!rejected) return 1;
    std::vector<cp_geometry::Point> p{{0,0},{0.25L,0},{0,0.25L}};
    std::size_t calls=0,sum=0;
    try {
        cp_geometry::for_each_directed_line(p,[&](auto,auto,auto left){++calls;sum+=left;});
    } catch(const std::invalid_argument&) {
#if defined(__clang__)
        return 0;
#else
        return 2;
#endif
    }
    return calls==6 && sum==3 ? 0:3;
}
''')
    flagged=temporary/'directed_flags'
    subprocess.run([compiler,*flags,'-O3','-ffast-math',str(source),'-o',str(flagged)],check=True)
    subprocess.run([str(flagged)],check=True)
    # Detect non-inline functions / header globals that break ordinary linking.
    source_a=temporary/'a.cpp'
    source_b=temporary/'b.cpp'
    source_a.write_text('#include "geometry/float/base.hpp"\nlong double area() {return cp_geometry::circle_area({{0,0},1});}\n')
    source_b.write_text('#include "geometry/float/base.hpp"\nlong double area(); int main() {return area()>0?0:1;}\n')
    output=temporary/'linked'
    subprocess.run([compiler,*flags,str(source_a),str(source_b),'-o',str(output)],check=True)
    subprocess.run([str(output)],check=True)
    source_a.write_text('#include "heuristic/search.hpp"\nstd::uint64_t search_sample() {return cp_search::SearchRandom(0)();}\n')
    source_b.write_text('#include "heuristic/search.hpp"\nstd::uint64_t search_sample(); int main() {return search_sample()!=0?0:1;}\n')
    subprocess.run([compiler,*flags,str(source_a),str(source_b),'-o',str(output)],check=True)
    subprocess.run([str(output)],check=True)
    source.write_text('''#include "geometry/integer/base.hpp"
#include "heuristic/search.hpp"
#include "my_template.hpp"
int main() {
    cp_geometry::Rational value(1,3);
    CP_DECLARE_VEC2(int, grid, 2, 3, 7);
    return value*3==1 && grid[1][2]==7 && CP_BIT_TEST(4,2) ? 0 : 1;
}
''')
    subprocess.run([compiler,*flags,str(source),'-o',str(output),'-lquadmath'],check=True)
    subprocess.run([str(output)],check=True)
    # Competition submissions also paste the source instead of including it.
    pasted=temporary/'pasted.cpp'
    pasted.write_text((ROOT/'modular/modint1.cpp').read_text()+
        '\nint main() { modular::mint a=2; return (a*a).val()==4 ? 0 : 1; }\n')
    subprocess.run([compiler,*flags,str(pasted),'-o',str(output)],check=True)
    subprocess.run([str(output)],check=True)
    source_a.write_text('#include "modular/modint1.cpp"\nmodular::mint choose_two() {return modular::C(5,2);}\n')
    source_b.write_text('#include "modular/modint1.cpp"\nmodular::mint choose_two(); int main() {return choose_two()==10?0:1;}\n')
    subprocess.run([compiler,*flags,str(source_a),str(source_b),'-o',str(output)],check=True)
    subprocess.run([str(output)],check=True)
print('Standalone headers and multiple translation units passed.')
