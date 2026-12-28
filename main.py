import os


def solve_one(U, raw_masks):
    # Deduplicate, drop empty subsets.
    masks = list({m for m in raw_masks if m})
    full = (1 << U) - 1
    union = 0
    for m in masks:
        union |= m
    if union != full:
        return -1
    # Keep only maximal subsets: a subset of another is never better.
    # A dominating subset must contain m's rarest element, so only kept
    # subsets through that element need checking.
    masks.sort(key=int.bit_count, reverse=True)
    raw_degree = [0] * U
    raw_size_sum = [0] * U
    for m in masks:
        sz = m.bit_count()
        mm = m
        while mm:
            lsb = mm & -mm
            e = lsb.bit_length() - 1
            raw_degree[e] += 1
            raw_size_sum[e] += sz
            mm ^= lsb
    kept = []
    kept_through = [[] for _ in range(U)]
    for m in masks:
        rarest = -1
        rarest_deg = 1000
        mm = m
        while mm:
            lsb = mm & -mm
            e = lsb.bit_length() - 1
            if raw_degree[e] < rarest_deg:
                rarest_deg = raw_degree[e]
                rarest = e
            mm ^= lsb
        for t in kept_through[rarest]:
            if m | t == t:
                break
        else:
            kept.append(m)
            mm = m
            while mm:
                lsb = mm & -mm
                kept_through[lsb.bit_length() - 1].append(m)
                mm ^= lsb
    masks = kept
    M = len(masks)
    sizes = [m.bit_count() for m in masks]
    degree = [len(c) for c in kept_through]

    # Renumber elements rarest first (fewest covering subsets), so the
    # lowest set bit of a remaining mask is the most constrained
    # uncovered element.
    order = sorted(range(U), key=lambda e: (degree[e], raw_size_sum[e]))
    inv = [0] * U
    for new, old in enumerate(order):
        inv[old] = new
    remapped = []
    elems = []
    for m in masks:
        nm = 0
        es = []
        mm = m
        while mm:
            lsb = mm & -mm
            e = inv[lsb.bit_length() - 1]
            nm |= 1 << e
            es.append(e)
            mm ^= lsb
        remapped.append(nm)
        elems.append(es)
    masks = remapped
    coverers = [[] for _ in range(U)]
    for i, es in enumerate(elems):
        for e in es:
            coverers[e].append(i)
    degree = [len(c) for c in coverers]
    conflict = [0] * U
    for e in range(U):
        c = 0
        for i in coverers[e]:
            c |= masks[i]
        conflict[e] = c

    # Greedy upper bound.
    rem = full
    ub = 0
    while rem:
        best_gain = -1
        best_mask = 0
        for m in masks:
            g = (m & rem).bit_count()
            if g > best_gain:
                best_gain = g
                best_mask = m
        rem &= ~best_mask
        ub += 1

    # Capacity lower bound by remaining element count: smallest k whose
    # k largest subset sizes add up to at least pc.
    prefix = [0]
    for s in sizes:  # masks already sorted by size descending
        prefix.append(prefix[-1] + s)
    lb_by_pc = [0] * (U + 1)
    k = 0
    for pc in range(U + 1):
        while prefix[k] < pc:
            k += 1
        lb_by_pc[pc] = k

    # Fractional packing weights: w_e >= 0 with sum over any subset <= 1,
    # so the weight of the still-uncovered elements lower-bounds the sets
    # needed. Start from 1 / (average size of covering subsets), scaled
    # down until every subset load is at most 1.
    size_sum = [0] * U
    for i, es in enumerate(elems):
        sz = sizes[i]
        for e in es:
            size_sum[e] += sz
    weight = [degree[e] / size_sum[e] for e in range(U)]
    loads = [sum(map(weight.__getitem__, es)) for es in elems]
    max_load = max(loads)
    if max_load > 1.0:
        weight = [w / max_load for w in weight]
        loads = [load / max_load for load in loads]
    # One coordinate-ascent pass, smallest conflict first: raise each
    # weight until some covering subset is tight.
    slack = [1.0 - load for load in loads]
    conf_size = [c.bit_count() for c in conflict]
    for e in sorted(range(U), key=conf_size.__getitem__):
        cov = coverers[e]
        delta = min(map(slack.__getitem__, cov))
        if delta > 1e-12:
            weight[e] += delta
            for i in cov:
                slack[i] -= delta
    w_full = sum(weight)

    def packing(rem_mask, limit):
        # Greedy set of elements no two sharing a subset.
        cand = rem_mask
        cnt = 0
        while cand:
            e = (cand & -cand).bit_length() - 1
            cnt += 1
            if cnt > limit:
                return cnt
            cand &= ~conflict[e]
        return cnt

    lb = lb_by_pc[U]
    p = packing(full, ub)
    if p > lb:
        lb = p
    dw = int(w_full - 1e-9) + (1 if w_full - 1e-9 > int(w_full - 1e-9) else 0)
    if dw > lb:
        lb = dw
    if lb >= ub:
        return ub

    coverer_masks = [[masks[i] for i in coverers[e]] for e in range(U)]
    failed = {}

    def search(rem_mask, budget, w_rem):
        if not rem_mask:
            return True
        if budget == 0:
            return False
        if failed.get(rem_mask, -1) >= budget:
            return False
        cap_lb = lb_by_pc[rem_mask.bit_count()]
        if cap_lb > budget:
            if failed.get(rem_mask, -1) < cap_lb - 1:
                failed[rem_mask] = cap_lb - 1
            return False
        if w_rem > budget + 1e-9:
            w_lb = int(w_rem - 1e-9)
            if w_rem - 1e-9 > w_lb:
                w_lb += 1
            if failed.get(rem_mask, -1) < w_lb - 1:
                failed[rem_mask] = w_lb - 1
            return False
        pack_lb = packing(rem_mask, budget)
        if pack_lb > budget:
            if failed.get(rem_mask, -1) < pack_lb - 1:
                failed[rem_mask] = pack_lb - 1
            return False
        # Branch on the most constrained uncovered element: elements are
        # numbered rarest first, so it is the lowest set bit. Candidate
        # residuals, largest first, dominated ones dropped; a candidate
        # must cover enough that the rest fits in budget - 1 largest
        # subsets.
        nb = budget - 1
        min_gain = rem_mask.bit_count() - prefix[nb]
        best_e = (rem_mask & -rem_mask).bit_length() - 1
        residuals = [r for s in coverer_masks[best_e]
                     if (r := s & rem_mask).bit_count() >= min_gain]
        residuals.sort(key=int.bit_count, reverse=True)
        cand = []
        for r in residuals:
            for t in cand:
                if r | t == t:
                    break
            else:
                cand.append(r)
        for r in cand:
            wr = w_rem
            mm = r
            while mm:
                lsb = mm & -mm
                wr -= weight[lsb.bit_length() - 1]
                mm ^= lsb
            if wr > nb + 1e-9:
                continue
            if search(rem_mask ^ r, nb, wr):
                return True
        if failed.get(rem_mask, -1) < budget:
            failed[rem_mask] = budget
        return False

    for budget in range(lb, ub):
        if search(full, budget, w_full):
            return budget
    return ub


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    with open(os.path.join(in_dir, name), "rb") as f:
        nums = list(map(int, f.read().split()))
    pos = 0
    t = nums[pos]
    pos += 1
    answers = []
    for _ in range(t):
        U = nums[pos]
        M = nums[pos + 1]
        pos += 2
        masks = []
        for _ in range(M):
            k = nums[pos]
            pos += 1
            mask = 0
            for _ in range(k):
                mask |= 1 << nums[pos]
                pos += 1
            masks.append(mask)
        answers.append(str(solve_one(U, masks)))
    out_path = os.path.join(out_dir, name[:-3] + ".out")
    with open(out_path, "w") as f:
        f.write("\n".join(answers) + "\n")
    os.chmod(out_path, 0o644)


if __name__ == "__main__":
    main()
