import collections
import csv
import subprocess
import os
import sys
import time

import numpy as np

from skbio import DistanceMatrix, TreeNode
from skbio.tree import nj

from concurrent.futures import ThreadPoolExecutor

def makeTree(D, ids, outPath):
    dm = DistanceMatrix(D, ids=ids)
    tree = nj(dm)
    tree.write(outPath)

def parse_LMBD(path):
    ELM_identifiers = []
    interactionDomainID = []
    interactionDomainDescription = []
    interactionDomainName = []

    with open(path, newline="") as f:
        reader = csv.reader(f, delimiter="\t")
        for line in reader:
            # line = line.strip()
            # terms = line.split("\t")
            # if len(line) == 0:
            #     continue
            if line[0] == ('ELM identifier'):
                continue
            else:
                # terms = [term.strip('"') for term in terms]
                ELM_identifiers.append(line[0])
                interactionDomainID.append(line[1])
                interactionDomainDescription.append(line[2])
                interactionDomainName.append(line[3])
    return ELM_identifiers, interactionDomainID, interactionDomainDescription, interactionDomainName

def buildHHM(interactionDomainID):
    interactionDomainID = set(interactionDomainID)
    interactionDomainID = {ID for ID in interactionDomainID if ID.startswith("PF")}
    # a3mPaths = []
    hhrPaths = []
    IDs = []
    hhmPaths = []
    awkLine = r'$2=="AC" && index($3, id".")==1 {f=1}  f && !/^#/ && NF==2 {print ">"$1; print $2}  /^\/\/$/ {f=0}'
    for ID in interactionDomainID:
        # awk f'$3=="ID" && $3=="{ID}"{f=1} f; /^\/\/$/{f=0}' Pfam-A.seed > f"{ID}.sto"
        # # stoPaths.append(f"{ID}".sto)
        # awk '!/^#/ && NF==2 {print ">"$1; print $2}' f"{ID}".sto > f"{ID}.a3m"
        with open(f"a3m/{ID}.a3m", "w") as out:
            subprocess.run(["awk", "-v", f"id={ID}", awkLine, "data/Pfam-A.seed"], stdout=out, check=True)
        if os.path.getsize(f"a3m/{ID}.a3m") == 0:
            print("not found:", ID)
            continue
        # a3mPaths.append(f"a3m/{ID}.a3m")
        IDs.append(ID)
    for ID in IDs:
        # newPath = a3mPath[:-4] + ".hhm"
        hhmPaths.append(f"hhm/{ID}.hhm")
        subprocess.run(["hhmake", "-i", f"a3m/{ID}.a3m", "-o", f"hhm/{ID}.hhm", "-M", "50", "-name", ID], check=True)
    for ID1 in IDs:
        for ID2 in IDs:
            # if hhmPath != hhmPath2:
            targetPath = f"hhm/{ID2}.hhm"
            hhrPath = f"hhr/{ID1}-{ID2}.hhr"
            subprocess.run(["hhalign", "-i", f"hhm/{ID1}.hhm", "-t", targetPath, "-o", hhrPath, "-v", "0"])
            hhrPaths.append(hhrPath)
    return hhrPaths

def makeTable(hhrPaths):

    scores = dict()
    # evals = dict()
    # probabs = dict()
    for hhrPath in hhrPaths:
        ID1, ID2 = hhrPath[4:-4].split("-")
        with open(hhrPath, "r") as f:
            for line in f:
                if line.startswith("Probab"):
                    line = line.strip()
                    line = line.split()
                    probab = line[0].split("=")
                    evalue = line[1].split("=")
                    score = line[2].split("=")
                    scores[(ID1, ID2)] = (float(score[1]), float(probab[1]), float(evalue[1]))
                    # probabs[(ID1, ID2)] = float(probab[1])
                    # evals[(ID1, ID2)] = float(evalue[1])
    with open("hhalign_scores.csv", "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["query", "target", "prob", "evalue", "score"])
        for (ID1, ID2) in scores:
            score, probab, evalue = scores[(ID1, ID2)]
            writer.writerow([ID1, ID2, probab, evalue, score])

def buildMatrix(csvPath):
    rows = []
    with open(csvPath, newline="") as f:
        reader = csv.reader(f)
        next(reader)
        for row in reader:
            rows.append((row[0], row[1], float(row[4])))
    ids = sorted({r[0] for r in rows} | {r[1] for r in rows})
    index = {ID: i for i, ID in enumerate(ids)}
    S = np.zeros((len(ids), len(ids)))
    for query, target, score in rows:
        S[index[query], index[target]] = score
    return S, ids

def toDistance(S):
    S = (S + S.T) / 2
    selfScores = np.diag(S)
    D = 1 - S / np.sqrt(np.outer(selfScores, selfScores))
    D = np.clip(D, 0, 1)
    np.fill_diagonal(D, 0)
    return D

def buildClans(clansPath):
    pfamsByClan = collections.defaultdict(list)
    clanOfPfam = {}

    with open(clansPath, newline="") as f:
        reader = csv.reader(f, delimiter="\t")
        for line in reader:
            if line[1] != "":
                pfamsByClan[line[1]].append(line[0])
                clanOfPfam[line[0]] = line[1]
    return pfamsByClan, clanOfPfam

def extractSeeds(wantedIDs, seedPath="data/Pfam-A.seed"):
    wantedIDs = set(wantedIDs)
    written = []
    out = None

    with open(seedPath, encoding="latin-1") as f:
        for line in f:
            if line.startswith("#=GF AC"):
                acc = line.split()[2].split(".")[0]
                if acc in wantedIDs:
                    out = open(f"a3m/{acc}.a3m", "w")
                    written.append(acc)

            elif line.startswith("//"):
                if out is not None:
                    out.close()
                out = None
            elif line.startswith("#") or not line.strip():
                continue

            elif out is not None:
                # TODO: split into name and seq, write ">name" then seq,
                # each on its own line (remember the "\n")
                line = line.split()
                out.write(">" + line[0] + "\n")
                out.write(line[1] + "\n")

    return written

def makeHHM(ID):
    path = f"hhm/{ID}.hhm"
    if os.path.exists(path):
        return ID
    result = subprocess.run(["hhmake", "-i", f"a3m/{ID}.a3m", "-o", f"hhm/{ID}.hhm", "-M", "50", "-name", ID, "-v", "0"])
    return ID

def alignPair(pair):
    ID1, ID2 = pair
    hhrPath = f"hhr/{ID1}-{ID2}.hhr"
    subprocess.run(["hhalign", "-i", f"hhm/{ID1}.hhm", "-t", f"hhm/{ID2}.hhm", "-o", hhrPath, "-v", "0"])
    with open(hhrPath, "r") as f:
        prob, evalue, score = 0.0, None, 0.0
        for line in f:
            if line.startswith("Probab"):
                fields = line.split()
                prob = float(fields[0].split("=")[1])
                evalue = float(fields[1].split("=")[1])
                score = float(fields[2].split("=")[1])
                break
    os.remove(hhrPath)
    return ID1, ID2, prob, evalue, score

def runRootAlignments(pfamsByClan, outPath="root_scores.csv", repsPath="clan_reps.tsv", workers=18, seed=42):
    import random
    random.seed(seed)

    reps = {}
    for clan in sorted(pfamsByClan):
        fams = [pf for pf in sorted(pfamsByClan[clan]) if os.path.exists(f"hhm/{pf}.hhm")]
        if fams:
            reps[clan] = random.choice(fams)
    with open(repsPath, "w", newline="") as f:
        writer = csv.writer(f, delimiter="\t")
        for clan, pf in reps.items():
            writer.writerow([clan, pf])

    repIDs = sorted(reps.values())
    pairs = [(a, b) for i, a in enumerate(repIDs) for b in repIDs[i:]]

    os.makedirs("hhr", exist_ok=True)
    with open(outPath, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["query", "target", "prob", "evalue", "score"])
        with ThreadPoolExecutor(workers) as ex:
            for n, row in enumerate(ex.map(alignPair, pairs), 1):
                writer.writerow(row)
    return reps

def alignAll(pairs, scores):
    pairs = [p for p in set(pairs) if p not in scores and p[::-1] not in scores]
    with ThreadPoolExecutor(18) as ex:
        for ID1, ID2, prob, evalue, score in ex.map(alignPair, pairs):
            scores[(ID1, ID2)] = score

def dist(scores, a, b):
    if a == b:
        return 0.0
    s = scores.get((a, b), scores.get((b, a)))
    denom = np.sqrt(scores[(a, a)] * scores[(b, b)])
    return min(max(1 - s / denom, 0), 1) if denom > 0 else 1.0

def farthestPoint(clans, pfamsByClan, startRep, scores, nReps=5):
    alignAll([(f, f) for c in clans for f in pfamsByClan[c]], scores)
    repsOf = {c: [startRep[c]] for c in clans}
    for k in range(nReps):
        active = [c for c in clans if len(repsOf[c]) == k + 1]
        alignAll([(repsOf[c][-1], f) for c in active for f in pfamsByClan[c]], scores)
        for c in active:
            rest = [f for f in pfamsByClan[c] if f not in repsOf[c]]
            if rest and k < nReps - 1:
                repsOf[c].append(max(rest, key=lambda f: min(dist(scores, f, r) for r in repsOf[c])))
    return repsOf

def clanTree(fams, reps, scores):
    if len(fams) == 1:
        return None
    if len(fams) == 2:
        half = dist(scores, fams[0], fams[1]) / 2
        return TreeNode(children=[TreeNode(name=fams[0], length=half), TreeNode(name=fams[1], length=half)])
    V = np.array([[dist(scores, f, r) for r in reps] for f in fams])
    D = np.abs(V[:, None] - V[None, :]).max(axis=2)
    return nj(DistanceMatrix(D, ids=fams))

def rootTree(reps, scores):
    alignAll([(a, b) for a in reps for b in reps if a <= b], scores)
    D = np.array([[dist(scores, a, b) for b in reps] for a in reps])
    return nj(DistanceMatrix(D, ids=reps))

def graft(root, clanTrees, startRep):
    tips = {t.name: t for t in root.tips()}
    for clan, sub in clanTrees.items():
        if sub is None:
            continue
        tip = tips[startRep[clan]]
        sub.name, sub.length = clan, tip.length
        parent = tip.parent
        parent.remove(tip)
        parent.append(sub)
    return root

def bigTree(clans=None):
    pfamsByClan, clanOfPfam = buildClans("data/Pfam-A.clans.tsv")
    with open("clan_reps.tsv", newline="") as f:
        startRep = dict(csv.reader(f, delimiter="\t"))
    if clans is None:
        ELM_identifiers, interactionDomainID, _, _ = parse_LMBD("elm_interaction_domains.tsv")
        clans = sorted({clanOfPfam[ID] for ID in interactionDomainID if ID in clanOfPfam})
    scores = {}
    repsOf = farthestPoint(clans, pfamsByClan, startRep, scores)
    clanTrees = {c: clanTree(pfamsByClan[c], repsOf[c], scores) for c in clans}
    root = rootTree(sorted(startRep[c] for c in clans), scores)
    graft(root, clanTrees, startRep).write("pfam_clan_tree.nwk")
    print(len(list(root.tips())), "tips,", sum(len(pfamsByClan[c]) for c in clans), "families")

def main():
    if "root" in sys.argv:
        pfamsByClan, clanOfPfam = buildClans("data/Pfam-A.clans.tsv")
        runRootAlignments(pfamsByClan)
    if "big" in sys.argv:
        bigTree()
    else:
        ELM_identifiers, interactionDomainID, interactionDomainDescription, interactionDomainName = parse_LMBD(
            "elm_interaction_domains.tsv")
        hhrPaths = buildHHM(interactionDomainID)
        makeTable(hhrPaths)
        S, ids = buildMatrix("hhalign_scores.csv")
        D = toDistance(S)
        makeTree(D, ids, "lmbd_tree.nwk")

        pfamsByClan, clanOfPfam = buildClans("data/Pfam-A.clans.tsv")
        allPfams = {pf for fams in pfamsByClan.values() for pf in fams}
        written = extractSeeds(allPfams, "data/Pfam-A.seed")
        with ThreadPoolExecutor(18) as ex:
            built = [ID for ID in ex.map(makeHHM, written) if ID is not None]

if __name__ == "__main__":
    main()