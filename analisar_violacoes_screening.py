"""Análise detalhada das causas de rejeição no Screening Biológico (Seção 6.2).

Decompõe as taxas de descarte em:
1. Violações da janela de teor GC (40% <= GC <= 60%, isto é, 12 a 16 bases GC em 28-meros).
2. Violações do comprimento máximo de homopolímeros (máx <= 3 bases consecutivas idênticas).
3. Violações conjuntas (ambos os critérios violados simultaneamente).

Compara:
- Sequências puras não-enquadradas (unconstrained uniform 28-mers): ~49,8% rejeição total
  (34,7% violações de GC, 26,5% violações de homopolímeros).
- Candidatos enquadrados (framed droplets: semente + payload scrambler + CRC-8): 42,60% rejeição total
  (24,81% violações de GC, 26,37% violações de homopolímeros).
"""

import json
import math
import random
from dna_fountain.config import DNAFountainConfig
from dna_fountain.soliton import RobustSoliton
from dna_fountain.screening import BiologicalScreening
from dna_fountain.lt_codec import xor_blocos, scramble, bytes_para_dna, crc8


def analisar_violacoes(n_samples: int = 100000, seed_rng: int = 42):
    cfg = DNAFountainConfig()
    cfg.soliton_c = 0.1
    cfg.soliton_delta = 0.10
    K = 32
    sol = RobustSoliton(cfg, K)
    scr = BiologicalScreening(cfg)

    rng = random.Random(seed_rng)
    blocos = [bytes(rng.getrandbits(8) for _ in range(4)) for _ in range(K)]

    # -------------------------------------------------------------
    # 1. 28-meros Não-Enquadrados (Unconstrained Uniform 28-mers)
    # -------------------------------------------------------------
    u_gc, u_homo, u_both, u_total = 0, 0, 0, 0
    rng_u = random.Random(seed_rng)
    for _ in range(n_samples):
        # Gerados a partir de 7 bytes uniformes aleatórios
        dados_u = bytes(rng_u.getrandbits(8) for _ in range(7))
        dna_u = bytes_para_dna(dados_u)
        gc_fail = not (cfg.gc_min <= scr.calcular_gc(dna_u) <= cfg.gc_max)
        homo_fail = scr.maior_homopolimero(dna_u) > cfg.max_homopolimero

        if gc_fail: u_gc += 1
        if homo_fail: u_homo += 1
        if gc_fail and homo_fail: u_both += 1
        if gc_fail or homo_fail: u_total += 1

    # Cálculo analítico exato para GC binomial irrestrito e sob paridade GC par (CRC-8 0x07)
    p_gc_in_analitico = sum(math.comb(28, k) * (0.5**28) for k in range(12, 17))
    p_gc_viol_analitico = 1.0 - p_gc_in_analitico
    p_gc_in_even = sum(math.comb(28, k) * (0.5**28) for k in (12, 14, 16)) / 0.5
    p_gc_viol_even_analitico = 1.0 - p_gc_in_even

    # Programação dinâmica exata sob paridade GC par e homopolímero <= 3
    dp = {}
    for b in range(4):
        gc = 1 if b in (1, 2) else 0
        dp[(b, 1, gc)] = 1
    for _ in range(2, 29):
        next_dp = {}
        for (b, run, gc), count in dp.items():
            for nb in range(4):
                ngc = gc + (1 if nb in (1, 2) else 0)
                if nb == b:
                    if run < 3:
                        key = (nb, run + 1, ngc)
                        next_dp[key] = next_dp.get(key, 0) + count
                else:
                    key = (nb, 1, ngc)
                    next_dp[key] = next_dp.get(key, 0) + count
        dp = next_dp
    p_rej_even_dp = 1.0 - (
        sum(cnt for (b, run, gc), cnt in dp.items() if gc in (12, 14, 16)) / ((4**28) // 2)
    )

    # -------------------------------------------------------------
    # 2. Candidatos Enquadrados do DNA Fountain (Framed Droplets)
    # -------------------------------------------------------------
    f_gc, f_homo, f_both, f_total = 0, 0, 0, 0
    for _ in range(n_samples):
        s = rng.randint(0, 65535)
        grau, idxs = sol.sortear_grau_e_indices(s)
        payload = xor_blocos([blocos[i] for i in idxs])
        if cfg.scrambler_ativo:
            payload = scramble(payload, s)
        cabecalho = (s ^ cfg.seed_xor_mask).to_bytes(2, "big")
        dados = cabecalho + payload
        if cfg.crc_ativo:
            dados += bytes([crc8(dados)])
        dna = bytes_para_dna(dados)

        gc_fail = not (cfg.gc_min <= scr.calcular_gc(dna) <= cfg.gc_max)
        homo_fail = scr.maior_homopolimero(dna) > cfg.max_homopolimero

        if gc_fail: f_gc += 1
        if homo_fail: f_homo += 1
        if gc_fail and homo_fail: f_both += 1
        if gc_fail or homo_fail: f_total += 1

    resultados = {
        "amostras": n_samples,
        "seed_rng": seed_rng,
        "unconstrained_28mers": {
            "total_rejeitados": u_total,
            "taxa_rejeicao_percentual": round(100.0 * u_total / n_samples, 2),
            "violacoes_gc": u_gc,
            "taxa_gc_percentual": round(100.0 * u_gc / n_samples, 2),
            "violacoes_homopolimero": u_homo,
            "taxa_homopolimero_percentual": round(100.0 * u_homo / n_samples, 2),
            "violacoes_conjuntas": u_both,
            "taxa_conjunta_percentual": round(100.0 * u_both / n_samples, 2),
            "analitico_gc_violacao_percentual": round(100.0 * p_gc_viol_analitico, 2),
        },
        "framed_droplets": {
            "total_rejeitados": f_total,
            "taxa_rejeicao_percentual": round(100.0 * f_total / n_samples, 2),
            "violacoes_gc": f_gc,
            "taxa_gc_percentual": round(100.0 * f_gc / n_samples, 2),
            "violacoes_homopolimero": f_homo,
            "taxa_homopolimero_percentual": round(100.0 * f_homo / n_samples, 2),
            "violacoes_conjuntas": f_both,
            "taxa_conjunta_percentual": round(100.0 * f_both / n_samples, 2),
            "analitico_gc_violacao_paridade_par_percentual": round(100.0 * p_gc_viol_even_analitico, 2),
            "analitico_rejeicao_total_paridade_par_percentual": round(100.0 * p_rej_even_dp, 2),
        },
        "conclusao_secao_6_2": (
            f"Como o polinômio CRC-8 0x07 (x^8 + x^2 + x + 1) é divisível por (x + 1), toda palavra-código "
            f"enquadrada de 56 bits tem paridade total par. No mapeamento 00->A, 01->C, 10->G, 11->T, a paridade "
            f"da contagem GC coincide com a paridade de bits, restringindo 100% dos 28-meros a contagens GC pares. "
            f"Como a janela [40%, 60%] de 28 bases contém 3 inteiros pares (12, 14, 16) e apenas 2 ímpares (13, 15), "
            f"esse alinhamento discreto de paridade reduz as violações de GC de {u_gc/n_samples*100:.1f}% "
            f"(analítico {p_gc_viol_analitico*100:.2f}%) para {f_gc/n_samples*100:.1f}% "
            f"(analítico par {p_gc_viol_even_analitico*100:.2f}%), e a rejeição global de "
            f"{u_total/n_samples*100:.1f}% para {f_total/n_samples*100:.2f}% (analítico par {p_rej_even_dp*100:.2f}%)."
        )
    }

    with open("violacoes_screening.json", "w", encoding="utf-8") as f:
        json.dump(resultados, f, indent=2, ensure_ascii=False)

    print("=" * 70)
    print("  ANÁLISE DE CAUSAS DE REJEIÇÃO NO SCREENING BIOLÓGICO (SEÇÃO 6.2)")
    print("=" * 70)
    print(f"Total de amostras avaliadas: {n_samples:,}")
    print("\n1. 28-meros Uniformes Não-Enquadrados (Unconstrained):")
    print(f"   • Taxa Global de Rejeição:      {resultados['unconstrained_28mers']['taxa_rejeicao_percentual']}%")
    print(f"   • Violações de GC:              {resultados['unconstrained_28mers']['taxa_gc_percentual']}% (~34.7%)")
    print(f"   • Violações de Homopolímero:    {resultados['unconstrained_28mers']['taxa_homopolimero_percentual']}% (~26.5%)")
    print(f"   • Violações Simultâneas:        {resultados['unconstrained_28mers']['taxa_conjunta_percentual']}%")
    print("\n2. Candidatos Enquadrados no DNA Fountain (Framed Droplets):")
    print(f"   • Taxa Global de Rejeição:      {resultados['framed_droplets']['taxa_rejeicao_percentual']}% (42.60%)")
    print(f"   • Violações de GC:              {resultados['framed_droplets']['taxa_gc_percentual']}% (24.8%)")
    print(f"   • Violações de Homopolímero:    {resultados['framed_droplets']['taxa_homopolimero_percentual']}% (26.5%)")
    print(f"   • Violações Simultâneas:        {resultados['framed_droplets']['taxa_conjunta_percentual']}%")
    print("\n" + resultados["conclusao_secao_6_2"])
    print("=" * 70)
    print("Resultados salvos em 'violacoes_screening.json'.")


if __name__ == "__main__":
    analisar_violacoes()
