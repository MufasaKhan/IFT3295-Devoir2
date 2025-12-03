from plast import (
    DATA_DIR,
    _kept_positions,
    _resolve_data_file,
    extend_hits,
    find_seed_hits,
    fuse_hsps,
    parse_fasta,
    score_and_filter_hsps,
)


def run_unknown_queries(unknown_path: str,
                        db_path: str,
                        E: int = 4,
                        ss: float = 1e-3,
                        seed: str = "11111111111") -> None:

    unknown_path = _resolve_data_file(unknown_path)
    db_path = _resolve_data_file(db_path)

    # charger la banque de données
    db_entries = parse_fasta(db_path)
    # charger les séquences "unknown"
    unknown_entries = parse_fasta(unknown_path)

    # longueur effective du k-mer (nb de positions gardées par la graine)
    seed_len = len(_kept_positions(seed))

    for q_name, q_seq in unknown_entries:
        q_seq = q_seq.upper()
        print(f"\n### Query: {q_name}")

        # 1) graines
        hits = find_seed_hits(q_seq, seed, db_entries)

        if not hits:
            print("# Aucun hit de graine trouvé.")
            continue

        # 2) extension gloutonne
        hsps = extend_hits(q_seq, db_entries, hits, seed_len, E)

        # 3) fusion des HSPs chevauchants
        fused_hsps = fuse_hsps(q_seq, db_entries, hsps)

        # 4–5–6) bitscore, e-value, filtrage, 1 HSP significatif par séquence
        final_hsps = score_and_filter_hsps(
            fused_hsps, db_entries, len(q_seq), ss
        )

        if not final_hsps:
            print("# Aucun HSP significatif (e-value > ss).")
            continue

        # affichage des HSPs significatifs pour cette query (triés par pertinence)
        db_dict = dict(db_entries)
        sorted_hsps = sorted(
            final_hsps,
            key=lambda h: (-h["bitscore"], h["evalue"], -h["score"])
        )
        for h in sorted_hsps:
            name = h["seq"]
            q_start, q_end = h["q_start"], h["q_end"]
            db_start, db_end = h["db_start"], h["db_end"]
            S = h["score"]
            B = h["bitscore"]
            e = h["evalue"]

            q_sub = q_seq[q_start:q_end]
            db_sub = db_dict[name][db_start:db_end]

            # bornes inclusives pour coller au TP (fin - 1)
            q_end_incl = q_end - 1
            db_end_incl = db_end - 1

            print(f">{name}")
            print(f"# Best HSP score:{S:.2f}, bitscore:{B:.2f}, evalue:{e:.2e}")
            print(f"{q_start} {q_sub} {q_end_incl}")
            print(f"{db_start} {db_sub} {db_end_incl}")


if __name__ == "__main__":
    run_unknown_queries(
        unknown_path=str(DATA_DIR / "unknown.fasta"),
        db_path=str(DATA_DIR / "tRNAs.fasta"),
        E=4,
        ss=1e-3,
        seed="11111111111"
    )
