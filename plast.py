import os
import sys
import math
from typing import Dict, List, Optional, Tuple

def read_args(argv: Optional[List[str]] = None):
    """
    Supported flags: -i, -db, -E, -ss, -seed
    Returns a dict.
    """
    if argv is None:
        argv = sys.argv[1:]

    # defaults
    result = {
        'input_seq': None,
        'db_path': None,
        'E': 4,              # seuil de drop (x) pour l'extension
        'ss': 1e-3,          # seuil de significativité (e-value max)
        'seed': '11111111111',
        'k': None,           # nombre de positions gardées dans la graine
        'raw_argv': list(argv)
    }

    i = 0
    while i < len(argv):
        a = argv[i]
        if a in ('-i', '--input'):
            result['input_seq'] = argv[i+1].strip().upper()
        elif a == '-db':
            result['db_path'] = argv[i+1].strip()
        elif a == '-E':
            result['E'] = int(argv[i+1])
        elif a == '-ss':
            result['ss'] = float(argv[i+1])
        elif a == '-seed':
            result['seed'] = argv[i+1].strip()
        i += 2

    # k = nombre de positions gardées par la graine
    result['k'] = len(_kept_positions(result['seed']))
    return result


def _kept_positions(seed: str) -> List[int]:
    """Return indices to keep for a seed mask."""
    skip_chars = {'0', '.', '-', ' '}
    return [idx for idx, char in enumerate(seed) if char not in skip_chars]


def generate_seed_kmers(sequence: str, seed: str) -> List[Tuple[str, int]]:
    """
    Generate all seed-based k-mers from a sequence.
    """
    sequence = sequence.upper()
    seed = seed.strip()
    kept_positions = _kept_positions(seed)
    L = len(seed)       # window length (longueur de la graine en positions)
    K = len(kept_positions)  # nombre de nucléotides effectivement gardés

    if L == 0 or K == 0:
        return []

    kmers: List[Tuple[str, int]] = []
    for i in range(len(sequence) - L + 1):
        window = sequence[i:i + L]
        kmer = ''.join(window[pos] for pos in kept_positions)
        kmers.append((kmer, i))
    return kmers


def parse_fasta(path: str) -> List[Tuple[str, str]]:
    """Load a FASTA file into (name, sequence)."""
    entries: List[Tuple[str, str]] = []
    name: Optional[str] = None
    seq_parts: List[str] = []

    with open(path, 'r') as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                if name is not None:
                    entries.append((name, ''.join(seq_parts)))
                name = line[1:].strip()
                seq_parts = []
            else:
                seq_parts.append(line)

    if name is not None:
        entries.append((name, ''.join(seq_parts)))

    return entries


def build_seed_index(db_entries: List[Tuple[str, str]], seed: str) -> Dict[str, List[Tuple[str, int]]]:
    """
    Build an index mapping masked k-mer -> list of (seq_name, start_idx).
    """
    kept_positions = _kept_positions(seed)
    L = len(seed)
    K = len(kept_positions)

    index: Dict[str, List[Tuple[str, int]]] = {}
    if L == 0 or K == 0:
        return index

    for name, seq in db_entries:
        seq = seq.upper()
        for i in range(len(seq) - L + 1):
            window = seq[i:i + L]
            key = ''.join(window[pos] for pos in kept_positions)
            index.setdefault(key, []).append((name, i))

    return index


def find_seed_hits(query_seq: str, seed: str, db_entries: List[Tuple[str, str]]):
    """
    Returns a list of (seq_name, query_start, db_start, kmer).
    """
    kmers = generate_seed_kmers(query_seq, seed)
    index = build_seed_index(db_entries, seed)
    hits: List[Tuple[str, int, int, str]] = []

    for kmer, q_start in kmers:
        for db_name, db_start in index.get(kmer, []):
            hits.append((db_name, q_start, db_start, kmer))
    return hits


def _score_base(a: str, b: str) -> int:
    return 5 if a == b else -4


def extend_hit(query, db, q_start, db_start, seed_len, drop_threshold):
    """
    Extension gloutonne selon l'énoncé :

      - on étend d'un nucléotide à gauche OU à droite (meilleur delta, gauche en cas d'égalité)
      - on garde un score cumulé courant (curr_score)
      - on retient aussi le meilleur score atteint (best_score) pour le SEUIL
      - on arrête quand best_score - curr_score > drop_threshold
        et on annule la DERNIÈRE extension

    À la fin, on retourne la FENÊTRE FINALE (q_start..q_right, db_start..d_right)
    et le score courant, pas nécessairement le maximum interne.
    """
    query = query.upper()
    db = db.upper()

    # bornes internes de la fenêtre courante
    q_left = q_start - 1
    d_left = db_start - 1
    q_right = q_start + seed_len
    d_right = db_start + seed_len

    # score initial sur le seed
    curr_score = sum(_score_base(query[q_start + i], db[db_start + i])
                     for i in range(seed_len))
    best_score = curr_score  # pour le seuil uniquement

    while True:
        left_delta = _score_base(query[q_left], db[d_left]) if q_left >= 0 and d_left >= 0 else None
        right_delta = _score_base(query[q_right], db[d_right]) if q_right < len(query) and d_right < len(db) else None

        if left_delta is None and right_delta is None:
            break  # plus rien à étendre

        # choisir le meilleur mouvement (gauche en cas d'égalité)
        if right_delta is None or (left_delta is not None and left_delta >= right_delta):
            move = 'L'
            delta = left_delta
        else:
            move = 'R'
            delta = right_delta

        # appliquer l'extension
        curr_score += delta
        if move == 'L':
            q_left -= 1
            d_left -= 1
            q_start -= 1
            db_start -= 1
        else:
            q_right += 1
            d_right += 1

        # mise à jour du meilleur score atteint (pour le seuil)
        if curr_score > best_score:
            best_score = curr_score

        # test de seuil : si on descend TROP en dessous du meilleur score
        # IMPORTANT : strictement ">" et pas ">="
        if best_score - curr_score > drop_threshold:
            # on annule CETTE dernière extension
            if move == 'L':
                q_start += 1
                db_start += 1
                q_left += 1
                d_left += 1
            else:
                q_right -= 1
                d_right -= 1
            curr_score -= delta
            break

    # on retourne la fenêtre FINALE (q_start..q_right) et le score courant
    return q_start, q_right, db_start, d_right, curr_score



def extend_hits(query_seq, db_entries, hits, seed_len, drop_threshold):
    hsps = []
    query_seq = query_seq.upper()
    db_map = {name: seq.upper() for name, seq in db_entries}

    for db_name, q_start, db_start, kmer in hits:
        db_seq = db_map[db_name]
        q_s, q_e, d_s, d_e, score = extend_hit(
            query_seq, db_seq, q_start, db_start, seed_len, drop_threshold
        )
        hsps.append({
            "seq": db_name,
            "q_start": q_s,
            "q_end": q_e,
            "db_start": d_s,
            "db_end": d_e,
            "score": score,
            "seed_kmer": kmer,
        })
    return hsps


def fuse_hsps(query_seq: str,
              db_entries: List[Tuple[str, str]],
              hsps: List[Dict]) -> List[Dict]:
    """
    Étape 1.5 : Fusion des HSPs chevauchants impliquant les mêmes séquences.
    """
    if not hsps:
        return []

    query = query_seq.upper()
    db_map = {name: seq.upper() for name, seq in db_entries}

    # 1) Regrouper par (seq_name, diagonale)
    groups: Dict[Tuple[str, int], List[Dict]] = {}
    for h in hsps:
        diag = h["q_start"] - h["db_start"]
        key = (h["seq"], diag)
        groups.setdefault(key, []).append(h)

    fused: List[Dict] = []

    # 2) Pour chaque groupe, fusionner les intervalles qui se chevauchent
    for (seq_name, diag), lst in groups.items():
        lst = sorted(lst, key=lambda h: h["q_start"])
        current = dict(lst[0])  # copie

        for h in lst[1:]:
            # chevauchement ou contigu en query
            if h["q_start"] <= current["q_end"]:
                new_q_start = min(current["q_start"], h["q_start"])
                new_q_end = max(current["q_end"], h["q_end"])
                new_db_start = new_q_start - diag
                new_db_end = new_q_end - diag
                current["q_start"] = new_q_start
                current["q_end"] = new_q_end
                current["db_start"] = new_db_start
                current["db_end"] = new_db_end
            else:
                fused.append(current)
                current = dict(h)

        fused.append(current)

    # 3) Recalculer le score de chaque HSP fusionné
    fused_scored: List[Dict] = []
    for h in fused:
        db_seq = db_map[h["seq"]]
        score = 0
        qi = h["q_start"]
        di = h["db_start"]
        while qi < h["q_end"] and di < h["db_end"]:
            score += _score_base(query[qi], db_seq[di])
            qi += 1
            di += 1
        h["score"] = score
        fused_scored.append(h)

    return fused_scored


# ------------ ÉTAPE 1.6 : bitscore, e-value, filtrage -----------------

def compute_bitscore(S: int, lam: float = 0.192, K: float = 0.176) -> int:
    """Calcule le bitscore B à partir du score brut S."""
    return round((lam * S - math.log(K)) / math.log(2))


def compute_evalue(B: int, m: int, n: int) -> float:
    """Calcule la e-value e = m * n * 2^{-B}."""
    return m * n * (2 ** (-B))


def score_and_filter_hsps(hsps: List[Dict],
                          db_entries: List[Tuple[str, str]],
                          query_len: int,
                          ss_threshold: float) -> List[Dict]:
    """
    Étape 1.6 :
      - calcule bitscore et e-value pour chaque HSP
      - garde seulement ceux avec e-value <= ss_threshold
      - pour chaque séquence, garde le HSP au meilleur bitscore
    """
    if not hsps:
        return []

    # m = taille totale des séquences de la banque
    m = sum(len(seq) for _, seq in db_entries)
    n = query_len

    # calcul bitscore + e-value + filtrage par e-value
    significant: List[Dict] = []
    for h in hsps:
        S = h["score"]
        B = compute_bitscore(S)
        e = compute_evalue(B, m, n)
        h["bitscore"] = B
        h["evalue"] = e
        if e <= ss_threshold:
            significant.append(h)

    if not significant:
        return []

    # un seul HSP significatif par séquence : celui au meilleur bitscore
    best_per_seq: Dict[str, Dict] = {}
    for h in significant:
        name = h["seq"]
        if name not in best_per_seq:
            best_per_seq[name] = h
        else:
            # garder le HSP au meilleur bitscore
            cur = best_per_seq[name]
            if h["bitscore"] > cur["bitscore"]:
                best_per_seq[name] = h
            elif h["bitscore"] == cur["bitscore"]:
                # tie-breaker possible : plus grand score brut
                if h["score"] > cur["score"]:
                    best_per_seq[name] = h

    return list(best_per_seq.values())


# ----------------------------------------------------------------------

if __name__ == "__main__":
    args = read_args()
    input_seq = args["input_seq"]

    if args["db_path"]:
        db_entries = parse_fasta(args["db_path"])
        hits = find_seed_hits(input_seq, args["seed"], db_entries)

        # Debug éventuellement :
        # for db_name, q_start, db_start, kmer in hits:
        #     print(f"{db_name}\tq:{q_start}\tdb:{db_start}\t{kmer}")

        # seed_len = longueur effective du k-mer (nombre de positions gardées)
        seed_len = args["k"]

        # Étape 1.4 : extension gloutonne
        hsps = extend_hits(input_seq, db_entries, hits, seed_len, args["E"])

        # Étape 1.5 : fusion des HSPs chevauchants
        fused_hsps = fuse_hsps(input_seq, db_entries, hsps)

        # Étape 1.6 : bitscore, e-value, filtrage, 1 HSP / séquence
        final_hsps = score_and_filter_hsps(
            fused_hsps, db_entries, len(input_seq), args["ss"]
        )

        # Affichage dans un style proche de l’énoncé
        for h in final_hsps:
            name = h["seq"]
            q_start, q_end = h["q_start"], h["q_end"]
            db_start, db_end = h["db_start"], h["db_end"]
            S = h["score"]
            B = h["bitscore"]
            e = h["evalue"]

            q_sub = input_seq[q_start:q_end]
            db_seq = dict(db_entries)[name]
            db_sub = db_seq[db_start:db_end]
            q_end_inclusive = q_end - 1
            db_end_inclusive = db_end - 1

            print(f">{name}")
            print(f"# Best HSP score:{S:.2f}, bitscore:{B:.2f}, evalue:{e:.2e}")
            # tu peux ajuster +1 si tu veux du 1-based dans l'affichage
            print(f"{q_start} {q_sub} {q_end_inclusive}")
            print(f"{db_start} {db_sub} {db_end_inclusive}")
