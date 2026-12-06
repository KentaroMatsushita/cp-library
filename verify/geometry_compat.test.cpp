#include "my_template.hpp"
#include <sstream>
#include "geometry/float/geometry.hpp"
#include "data_structure/kd_tree.hpp"
using namespace cp_geometry;

int main() {
    std::istringstream input("7");
    auto* previous=std::cin.rdbuf(input.rdbuf());
    // This expanded to IN(value), ambiguous with the old enum constant IN.
    INT(value);
    std::cin.rdbuf(previous);
    assert(value==7);
    ConvexPolygon square({{0,0},{2,0},{2,2},{0,2}});
    assert(square.contains({1,1})==Location::inside);
    assert(square.contains({0,1})==Location::boundary);
    assert(square.contains({3,1})==Location::outside);
    std::vector<int> values{3,1,2}; std::sort(all(values)); assert(values.front()==1);
    cp_spatial::KDTree2D tree(square.vertices());
    assert(tree.nearest({0,0})->id==0);
}
