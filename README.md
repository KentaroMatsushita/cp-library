# cp_library

競技プログラミング用 C++ ライブラリ。日本語の使い方・前提条件・計算量と、再現可能な自動検証を整備しています。

- [説明サイト](https://kentaromatsushita.github.io/cp-library/)
- [公開リポジトリ](https://github.com/KentaroMatsushita/cp-library)
- [自動テスト](https://github.com/KentaroMatsushita/cp-library/actions/workflows/library.yml)

公開版には明示したライブラリと説明・テストだけを含めます。元の作業用リポジトリの Git 履歴、コンテスト回答、入力・出力、実行ファイルは移しません。

## 幾何

C++17 で使えます。実数版の基本テンプレートは `geometry/float/base.hpp` の1ファイルです。点・直線・線分・多角形・凸包・円・半平面交差を含むので、公開ページの **Copy** でそのまま貼り付けられます。整数・有理数の厳密版は `geometry/integer/base.hpp` を読み込むか、公開ページの **Bundle** で自前の有理数型ごとコピーできます。

`geometry/float/`（実数）と `geometry/integer/`（整数・有理数）には、同じ構成のヘッダが5つずつあります。使う版のフォルダから必要なヘッダを読み込みます。

| ヘッダ | 機能 |
| --- | --- |
| `base.hpp` | 基本幾何、凸包、円、半平面交差 |
| `algorithms.hpp` | 最近点対、Minkowski 和、重心、最小包含円、最大内接円 |
| `delaunay.hpp` | Delaunay 三角形分割、Voronoi 図、最大空円 |
| `power_diagram.hpp` | Power Diagram、重み付き Voronoi セル |
| `directed_line_enumeration.hpp` | 有向直線と左側点数の列挙 |

```cpp
#include "geometry/float/base.hpp"
using Geo = cp_geometry::RealGeometry<double>;
// 精度を変えるなら double を long double または cp_geometry::Float128 に変更。
Geo::Point a{0,0}, b{3,4};
auto length = Geo::distance(a,b);                 // 5
auto hull = Geo::convex_hull({a,b,{0,4},{1,3}});
auto area = Geo::polygon_area(hull);               // 6
auto region = Geo::half_plane_intersection({{-1,0,0},{0,-1,0},{1,0,3},{0,1,4}});
```

```cpp
#include "geometry/integer/base.hpp"
using Geo = cp_geometry::ExactGeometry<>;
using Q = Geo::Rational;
Geo::Line a({0,0},{3,1}), b({0,1},{3,0});
auto p = Geo::line_intersection(a,b);              // (3/2, 1/2)
auto q = Geo::Point{Q(1,3),Q(1,7)};
auto squared = p.distance2(q);
```

両版で点の `dot`、`cross`、`norm2`、`distance2`、`perpendicular` をメンバー関数として使えます。向き判定、線分交差、射影、面積、内外判定、凸包は `Geo::` から呼べます。厳密版では整数座標も有理数として扱い、交点などで分数が出ても値を保持します。既定は Boost の多倍長整数で、`ExactGeometry<long long>` は固定幅です。実数版の既定は `long double` です。

```cpp
#include "geometry/float/base.hpp"
namespace cg=cp_geometry;

int main() {
    cg::ConvexPolygon p({{0,0},{4,0},{4,3},{0,3}});
    auto where=p.contains({1,1}); // cg::Location::inside
    auto hit=p.line_intersections(cg::Line({-1,1},{5,1}));
    std::vector<cg::HalfPlane> h{{-1,0,0},{0,-1,0},{1,0,4},{0,1,3}};
    auto region=cg::half_plane_intersection(h); // a*x+b*y<=c
    cg::Circle a({0,0},1), b({1,0},1);
    auto lens=cg::circle_overlap_area(a,b);
    auto clipped=cg::circle_polygon_intersection_area(a,p.vertices());
}
```

内外判定・直線交点は各 O(log N)。既存の厳密凸包は `from_convex_hull` で O(N) 構築、任意点集合からは O(N log N)。円と多角形の共通面積 O(N)、円と円の共通面積 O(1)、最近点対 O(N log N)、厳密凸包の Minkowski 和 O(N+M) です。

半平面交差は `std::vector<cg::HalfPlane>{{a,b,c}, ...}` を受け取ります。矩形内版 O(N log N)、一般版は期待 O(N log N)・最悪 O(N²) で、空・非有界・有界多角形・有界退化を区別します。退化領域では実行可能点だけを返します。

判定定数の旧 `IN/ON/OUT` は入力関数と競合するため廃止し、`Location::inside/boundary/outside` に変更しました。普段の `my_template.hpp` と両方の include 順でテストしています。従来名の座標は long double、絶対誤差 1e-12。精度・退化・前提条件は各説明ページを参照してください。

## 有理数・binary128

幾何全体は `PointT<T>`、`LineT<T>`、`ConvexPolygonT<T>`、`CircleT<T>`、`VoronoiDiagramT<T>` 等で座標型を選べます。KD-tree は `cp_spatial::KDTree2DT<T>`。従来の名前は long double 版の別名です。

```cpp
#include "geometry/integer/base.hpp"
#include "geometry/integer/algorithms.hpp"
namespace cg=cp_geometry;
using Q=cg::Rational;
std::vector<cg::PointT<Q>> p{{0,0},{Q(1,3),0},{0,Q(1,7)}};
Q area=cg::polygon_area(cg::convex_hull(p)); // 1/42
auto disk=cg::minimum_enclosing_circle_squared(p); // center, radius_squared は Q

std::vector<cg::IntegerHalfPlane> h{{1,0,0},{-1,0,0}};
auto state=cg::half_plane_feasible_integer(h); // DEGENERATE: 直線x=0
// HalfPlaneFeasibility::EMPTY / DEGENERATE / POSITIVE_AREA

using F=__float128;
cg::PointT<F> a{strtoflt128("1.000000000000000000000000000001",nullptr),0};
```

有理数の演算は自前の `cp_arithmetic::RationalT<Integer>` です。`fraction/rational_base.hpp` の `Rational64`・`Rational128` は標準ヘッダだけで使えます。`fraction/rational.hpp` の `Rational` は整数部分に Boost の `cpp_int` を使う任意精度版で、従来の `cg::Rational` もこの型です。Boost の有理数型は使いません。

```cpp
#include "fraction/rational_base.hpp"
#include "geometry/float/base.hpp"
using Q=cp_arithmetic::Rational128; // RationalT<__int128>
using P=cp_geometry::PointT<Q>;
Q x(1,3), y(2,7);
Q z=x+y; // 13/21
std::vector<cp_geometry::HalfPlaneT<Q>> h{{1,0,0},{-1,0,0}};
auto state=cp_geometry::half_plane_feasible(h);
```

固定幅版は既約化・約分で中間値を抑え、収まらない演算は `std::overflow_error`、0除算は `std::domain_error` にします。最終値が収まっても中間値が超える場合は例外になるため、大きな厳密計算には任意精度版を使ってください。整数型を差し替える場合は `RationalT<自分の整数型>` も使えます。型に必要な演算は有理数の説明ページに記載しています。

交点・多角形面積・距離の二乗・Delaunay/Voronoi/Power・半平面・有向点対列挙等は有理数のまま厳密に計算します。平方根やπが必要な円の共通面積・最大内接円等は有理数入力から long double の近似値を返します。最小包含円は中心と半径の二乗なら厳密に返せます。O記号は算術・比較回数で、整数のビット長のコストが加わります。

`__float128` は計算と戻り値を binary128 のまま保ちます。GCC と libquadmath を使い、`g++ -std=c++17 -O2 main.cpp -lquadmath` でコンパイルします。通常の許容幅は1e-30。厳密版のヘッダには Boost 開発ヘッダが必要です（Ubuntu なら `sudo apt install libboost-dev`）。テンプレートの衝突マクロは `test` → `CP_BIT_TEST`、`vv` → `CP_DECLARE_VEC2` へ変更しました。

## Voronoi / Delaunay

```cpp
#include "geometry/float/delaunay.hpp"
#include "geometry/float/power_diagram.hpp"
namespace cg=cp_geometry;

std::vector<cg::Point> sites{{-1,0},{1,0},{0,2}};
cg::VoronoiDiagram diagram(sites);
auto cells=diagram.cells({-5,-5},{5,5}); // 通常の全セル O(N log N)
auto largest=cg::largest_empty_circle_in_box(diagram,{-5,-5},{5,5});
for(const auto& edge:diagram.edges()) {
    auto clipped=edge.clip({-5,-5},{5,5}); // 線分・半直線・直線に対応
}
std::vector<cg::PowerSite> weighted{{{-1,0},4},{{1,0},0}};
auto cell=cg::power_cell(weighted,0,{-5,-5},{5,5}); // 重み付き1セル O(N log N)
```

通常の Delaunay/Voronoi は O(N log N) 時間・O(N) メモリ。重複点の代表添字を保持し、共線・共円にも対応します。Power Diagram の距離は `|p-site|²-weight` で、円周までの距離による図ではありません。Power の全セルは O(N² log N) です。

最大空円の領域制約は **中心の位置だけ** に適用します。円板全体が領域内に収まる最大内接円とは異なります。矩形版 O(N log N)、M頂点の単純多角形版 O(NM + N log N)。関連問題は Galaxy War（5th UCup Wuhan H）、Panda Preserve（WF2018 G）、Euclidean MST（Library Checker）などです。通常の頂点・交点座標は long double の近似値です。詳細は各ページを参照してください。

## ヒューリスティック探索

C++17、`cp_search` 名前空間。`heuristic/beam_search.hpp`、`heuristic/simulated_annealing.hpp` を単独で使えます。両方まとめる場合は `heuristic/search.hpp`。外部ライブラリや共通テンプレートへの依存はありません。

ビームサーチは履歴を親参照の木で共有し、状態を1個だけ差分更新・巻き戻しして探索します。候補は最大ビーム幅だけを保持し、不採用枝を回収・再利用します。全員が共有する一本道は巡回から外すため、幅1の深い探索でも毎回先頭からやり直しません。

```cpp
struct State { int x=0; } state;
auto beam=cp_search::beam_search<int,int>(state,{100,20},
    [](const State& s,auto&& emit){emit(1,s.x+1);emit(2,s.x+2);},
    [](State& s,const int& move){s.x+=move;},
    [](State& s,const int& move){s.x-=move;});
// stateは初期状態へ復元済み。beam.actionsを適用すると最良状態を再現。
```

既定は最大化、`std::less<Score>{}` で最小化。同層の重複除去は `emit(action,score,key)`、停止判定は末尾の `stop()` コールバックです。履歴ノードに状態本体や評価値を持たせず、最悪 O(幅×深さ) の操作履歴と O(幅) の候補を保持します。

焼きなましは `propose(state,rng)`、`apply(state,move)`、`undo(state,move)` を渡します。applyは更新後スコア−更新前スコアを返し、不採用時だけundo。最良状態の保存は省略可能な `on_best` で行います。反復回数・時間制限、最小化・最大化、線形・指数温度に対応し、時計と温度はバッチ更新します。

`tools/benchmark_search.cpp` で状態コピー版との比較も実行できます。約16KBの状態・幅128・深さ120の参考計測では、コピー120,393回→0回、63.9ms→4.31ms。速度は入力と環境に依存し、時間の閾値はテストに使いません。

## 検証・サイト生成

各ソースページは Code を最初に表示し、右上の Copy で元ファイルをそのままコピーできます。Bundle で依存ファイルを展開したコードへ切り替え、まとめて Copy できます。Unbundle で元へ戻ります。標準ヘッダの include は残し、pragma once による重複を省きます。独自の長いガードやマクロ退避処理は追加しません。行番号・色分け表示、Depends on / Required by、表示中のコードの Download も利用できます。

複数の機能は[まとめてコピー](https://kentaromatsushita.github.io/cp-library/combine.html)で選択してください。共通の依存を一度だけ展開した1本を出力します。半平面交差＋有向直線列挙のプリセット、検索、選択URLの共有、Copy/Download、標準ヘッダの有無に対応しています。

追加の自己完結した C++17 ヘッダ:

- `data_structure/kd_tree.hpp`: 最近点・k 近傍・閉矩形内の列挙と個数・閉円板検索。`cp_spatial::KDTree2D`、元の入力 ID を保持。
- `geometry/float/algorithms.hpp`: 点集合の最小包含円。ランダム増分法で期待 O(N)。
- `geometry/float/algorithms.hpp`: 凸多角形 O(N log N + IN) と一般単純多角形の最大内接円。円板全体を内部に収め、半径の絶対誤差と探索上限を指定。`upper_bound` と `converged` で終了状態を確認できます。
- `geometry/float/directed_line_enumeration.hpp`: 全 N(N−1) 有向ペアと厳密に左側の点数を `callback(i,j,left_count)` で走査。通常版 `for_each_directed_line` と点数昇順版 `for_each_directed_line_by_left_count` は O(N²) 時間・O(N²) 追加メモリ。省メモリ版 `for_each_directed_line_low_memory` は O(N² log N) 時間・O(N) 追加メモリ。共線点は除外し、重複座標は例外。整数型の点なら signed/unsigned64 全範囲を厳密に判定します（GCC/Clang）。

必要環境は Python 3.10+ と GCC の C++20。テストとBundleのコンパイルは既定で `-std=c++20`、新しいヘッダは C++17 でも検証します。追加の Python パッケージや外部ジャッジ接続は不要です。一部の既存 SIMD ライブラリのテストには AVX2/BMI2/POPCNT が必要です。

```sh
python3 tools/check_headers.py
python3 tools/test_bundle.py
python3 tools/test.py --sanitize
python3 tools/build_docs.py
python3 tools/check_docs.py
python3 -m http.server 8000 --directory _site
```

ローカルでも `python3 tools/bundle.py geometry/float/base.hpp geometry/float/directed_line_enumeration.hpp -o bundled.cpp` のように複数指定できます。標準ヘッダを先に読み込む場合だけ `--no-system-includes` を付けます。個別に作ったBundleを複数連結せず、同時に必要なものを1回でまとめてください。普通の浮動小数点の幾何にquadmathは不要で、`__float128` の数学関数を使う場合は貼付前の `quadmath.h` と `-lquadmath` が必要です。

普段は必要なヘッダを `#include` して開発し、提出時に main ごと展開する方法も使えます。

```cpp
#include "geometry/float/base.hpp"
#include "geometry/float/directed_line_enumeration.hpp"
// あとは普段どおり main を書く
```

```sh
g++ -std=c++20 -O2 -iquote /path/to/cp_library a.cpp -o a
python3 tools/bundle_submission.py a.cpp -o submission.cpp
g++ -std=c++20 -O2 submission.cpp -o submission
```

`a.cpp` は変更せず、ライブラリの依存も含めた提出用ファイルを生成します。公開対象外のローカルincludeや未解決のincludeがある場合は、出力する前に停止します。

テストは素朴解とのランダム比較、境界ケースの回帰、AddressSanitizer/UndefinedBehaviorSanitizer を使います。全 API の網羅検証ではなく、各ページに対象のテストを表示します。説明があることとテスト成功は別の状態です。未実装・未完成の既存ファイルも、その状態を明記して残しています。

`CXX=clang++ python3 tools/test.py --sanitize` でコンパイラを変更、`--filter geometry.test.cpp` でテストを絞れます。テスト失敗時には古い成功結果を削除し、ソース・テストのハッシュが一致する場合だけ成功表示を出します。

既存の `.cpp` の多くは共通テンプレートやマクロに依存します。同名の別実装をまとめて include せず、各ページの前提条件を確認してください。引用ヘッダのパス指定には `-iquote /path/to/cp-library` を使えます。

## GitHub Actions と Pages

push / pull request でテスト、ページ生成、内部リンクと公開対象の検査を実行します。テスト失敗時には公開しません。

Pages 公開は初回だけ Settings → Pages で Source を **GitHub Actions** にし、Settings → Secrets and variables → Actions → Variables に **PUBLISH_LIBRARY_PAGES=true** を設定します。以後は main の成功ビルドから自動公開します。非公開の元リポジトリではこの変数を設定せず、検証だけ走らせられます。

公開版を直接更新する場合は通常通り commit / push してください。元の作業フォルダから公開用スナップショットを作る場合は、検証後に次を実行します。

```sh
python3 tools/export_public.py --output /path/to/separate-public-export
```

出力は公開対象のコード・説明・検証に限定し、元の `.git` はコピーしません。公開対象ディレクトリは `tools/library.py`、説明は `docs/catalog.json` と `docs/notes*.json`、検証範囲は `docs/coverage.json` で管理します。

## 出典

既存コードに記載された元作者・出典・ライセンスのコメントは維持しています。AtCoder Library の最大流ヘッダと必要な内部ヘッダを検証用依存として同梱し、そのライセンスは `ac-library/atcoder/LICENSE` に保持します。リポジトリ全体へ新しい一律のライセンスを付ける変更はしていません。
