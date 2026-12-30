"""Additional checks for the geometry of the rank-five example.

The proof of M(5)=19 uses verify.py alone. This file checks the differential
minor and the two comparisons of distances in Sections 7 and 8. It identifies
the same local solution but does not repeat the proof of global optimality.
"""
import json
from verify import (DATA, arb, acb, arb_mat, acb_mat, fmpq, lengths, local,
                    phases, system)


def angular_minor():
    # Rows of the system occur in blocks (height, three angular derivatives).
    # In each of the first six blocks, differentiate the last three entries
    # in the 18 variable coefficients of the support. No height column.
    radius = arb(2) ** -39
    table = (DATA / "table.txt").read_text(encoding="ascii").split()
    box = [arb(arb(s), radius) for s in table]
    _, J, _, _ = system(box)
    sub = arb_mat([J[4*k+1+i][:18] for k in range(6) for i in range(3)])
    d = sub.det()
    assert 386 < d < 387
    print("18 angular derivatives, printed box, determinant:", d.str(14))


# Each row represents a weight and three angles in radians, in units of 10^-19.
# Reference edge 4. Branch + on the first row and branch - on the others.
POINTS = [
    (526315993244092329, -31392922911697673389, -10380476065832833994, 10581467689902626943),
    (76686358885597928, 2795472444756965241, 25708286186924013785, -24506929882914104175),
    (872560019184282866, 23884779970864624978, -30475068015002320792, -29134750684788904522),
    (209222689119166310, 27828897722072940187, -30068167310270983943, -30754932047399675225),
    (683836199304303551, -30259900760843769385, 31365946232303433954, 30176980484733299189),
    (324434734556109655, -21079168411034955702, 27681455884096812857, 31229555722438313198),
    (995176718362865945, -3606458411669381346, 24410458100012478952, -25915751894407449309),
    (339773161685934139, 13040436748187545046, 10500265505358047635, 14094179536769409171),
    (775869775792519561, 16952772748523960405, 21497427524722079344, 17790689136760807705),
    (234362543466115039, 19472452749322447520, 28469827327878496761, 17689861344610513768),
    (916341757741489898, 17874373523416748955, -22597853664625419962, 5387556858865737502),
    (129456107307021886, 17576779042646357973, -17009031363882012047, 5136905875428578044),
    (760568554522470255, 11598689754542114150, -788424263232988354, 8989225159816131192),
    (1040420998761682522, -17985331473243603722, -5330766029706589485, 17749873590255934388),
    (725779071397697439, -20188725948767961325, -16808932970953043081, -30544795457138107007),
    (354456297864089214, -15849858873828309367, -17029232356722194620, -18199307924383740035),
    (758095395339742788, -13109555020730699657, -14064455384938193564, -10226152398574673556),
    (276643623464818675, -11676576839372322850, -9617758712315907468, -430176329690176958),
]


def nearest_boundary(PH):
    # Squared Hilbert-Schmidt norm of a linear combination with coefficients x
    # is x^T G x. D maps the coordinate functionals on sum x_i=0 to their
    # Riesz representatives with respect to G.
    G = arb_mat([[abs(sum((x.conjugate()*y for x,y in zip(X,Y)), acb(0)))**2
                  for X in PH] for Y in PH])
    one = arb_mat([[1]]*19)
    A = G.inv()
    u = A * one
    D = A - u * u.transpose() / (one.transpose() * u)[0,0]
    assert all(D[14,14] > D[j,j] > 0 for j in range(19) if j != 14)
    dist = 1/(19*D[14,14].sqrt())
    assert arb("6.66548522e-7") < dist < arb("6.66548523e-7")
    for j in range(19):
        pj = (1-D[j,14]/D[14,14])/19
        if j != 14:
            assert arb("0.0076") < pj < arb("0.1041")
    print("Closest relative boundary point of the facet omits contact 15.")
    print("Hilbert-Schmidt distance within the facet:", dist.str(20))
    return D

def nearby_symbol(PH):
    scale = 10**19
    assert len(POINTS) == 18 and len(PH) == 19
    assert sum(row[0] for row in POINTS) == scale
    Z = []
    for k, (weight, *angles) in enumerate(POINTS):
        assert weight > 0 and len(angles) == 3
        t = [arb(fmpq(x,scale)) for x in angles]
        result = phases(t, 0, 1 if k == 0 else -1, lengths())
        assert result is not None
        Z.append(result[0])
    det = acb_mat([z[:5] for z in Z[:5]]).det()
    assert abs(det) > arb("0.10")
    # Both diagonals equal 1 exactly by construction and the rational weights.
    d2 = arb(0)
    for i in range(6):
        for j in range(i+1, 6):
            c = sum((z[i]*z[j].conjugate() for z in PH), acb(0))/19
            b = sum((r[0]*z[i]*z[j].conjugate() for r,z in zip(POINTS,Z)), acb(0))/scale
            d2 += 2*abs(c-b)**2
    distance = d2.sqrt()
    assert arb("6.94164931e-14") < distance < arb("6.94164932e-14")
    print("Nearby symbol has rank 5 and a representation by 18 terms.")
    print("Hilbert-Schmidt distance with moving phases:", distance.str(20))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run Python without -O or -OO.")
    obj = json.loads((DATA / "example.json").read_text(encoding="ascii"))
    # local sets 330-bit precision and proves the two local inclusions.
    _, contacts = local(obj)
    angular_minor()
    nearest_boundary(contacts)
    nearby_symbol(contacts)
    print("Additional geometry checks passed.")
