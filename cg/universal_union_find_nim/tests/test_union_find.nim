import std/unittest
import ../src/union_find_lib

suite "UnionFind":
  test "basic unite and find":
    var uf = initUnionFind(5)
    check uf.unite(0, 1)
    check uf.unite(1, 2)
    check not uf.unite(0, 2)
    check uf.find(0) == uf.find(2)
    check uf.find(0) != uf.find(3)

  test "canonical connectedComponents independent of edge order":
    let edgesA = @[(4'i32, 5'i32), (1'i32, 2'i32), (5'i32, 6'i32), (0'i32, 2'i32)]
    let edgesB = @[(0'i32, 2'i32), (5'i32, 6'i32), (4'i32, 5'i32), (1'i32, 2'i32)]
    let cA = connectedComponents(8, edgesA)
    let cB = connectedComponents(8, edgesB)
    check cA.componentCount == 4
    check cA.componentOf == cB.componentOf
    check cA.members == cB.members
    check cA.componentOf[0] == 0
    check cA.componentOf[3] == 1
    check cA.componentOf[4] == 2
    check cA.componentOf[7] == 3
