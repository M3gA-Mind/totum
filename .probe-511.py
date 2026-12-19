import json, sys
sys.path.insert(0, "/home/ubuntu/work/totum/worktrees/issue-499/tests")
from test_certificates import written
from totum import certificates
data = written("""
@theorem
def t():
    with given(y**2 > 0):
        re, im = complex_gamma(1, y)
        g = gamma_axis_norm(y)
        return show(g * y**2 == re**2 + im**2)
""")
print(certificates.check(data).problems)
print(json.dumps(data["statements"][0]))
print(data["theorems"])

import copy
T = data["statements"][0]
S = copy.deepcopy(T)
prefix = T["proofs"][0][:11]   # given + existence of the three atoms
ONE=[["1",[]]]
into = [ONE, [["1",[[1,1]]]], [["1",[[2,1]]]], [["1",[[3,1]]]]]
S["proofs"] = [prefix + [["sum", ">", ONE, [["1", [], []]]], ["use", 0, 0, into, [len(prefix)], []]]]
S["always"] = [["==", [["1",[[1,1]]], ["-1",[[2,2]]], ["-1",[[3,2]]]]]]
S["witness"] = T["witness"]
S["construction"] = [T["construction"][0], ["always", 0, [["normalized", [["1",[[1,1]]], ["-1",[[2,2]]], ["-1",[[3,2]]]]]]]]
S["given"] = T["given"]
data["statements"].append(S)
data["theorems"].append({"name":"bad","file":"","shows":[1]})
res = certificates.check(data)
print("PROBLEMS:", res.problems)

# sanity: a different claim must be rejected
d2 = copy.deepcopy(data)
d2["statements"][1]["always"] = [["==", [["1",[[1,1]]], ["-1",[[2,2]]]]]]
d2["statements"][1]["construction"][1] = ["always", 0, [["normalized", [["1",[[1,1]]], ["-1",[[2,2]]]]]]]
print("SANITY:", certificates.check(d2).problems)
print("shows", data["theorems"])
print(json.dumps(data["statements"][1]["proofs"][0][-2:]))
