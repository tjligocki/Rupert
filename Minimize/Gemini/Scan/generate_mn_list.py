import argparse
import sys

def generate_sorted_pairs(R1, S1, M, N, output_file="t_mn_custom_sorted.out"):
    if M * N == 1:
        print("Error: M * N cannot be 1 as it causes division by zero in the formula.", file=sys.stderr)
        sys.exit(1)

    pairs = []
    
    for n in range(1, N + 1):
        for m in range(1, min(n, M) + 1):
            term1 = (S1 - 1.0) / (float(M * N) - 1.0)
            term2 = float(m * n) - 1.0
            r_val = R1 * (1.0 + term1 * term2)
            t_val = r_val * m * (n ** 3)
            
            pairs.append((m, n, r_val, t_val))
            
    # Sort primarily by t(m,n). Ties are broken by n, then by m.
    pairs.sort(key=lambda x: (x[3], x[1], x[0]))
    
    with open(output_file, 'w') as f:
        f.write(f"{'m':>4} {'n':>4} {'r(m,n)':>22} {'t(m,n)':>25}\n")
        f.write("-" * 58 + "\n")
        for m, n, r_val, t_val in pairs:
            f.write(f"{m:>4} {n:>4} {r_val:>22.8e} {t_val:>25.8e}\n")
            
    print(f"Successfully wrote {len(pairs)} sorted pairs to '{output_file}'.")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Generate and sort (m,n) pairs by custom t(m,n) formula.")
    parser.add_argument("--R1", type=float, required=True, help="Scaling parameter R_1")
    parser.add_argument("--S1", type=float, required=True, help="Scaling parameter S_1")
    parser.add_argument("-M", type=int, required=True, help="Maximum m value (M)")
    parser.add_argument("-N", type=int, required=True, help="Maximum n value (N)")
    parser.add_argument("-o", "--output", type=str, default="t_mn_custom_sorted.out", help="Output file name")
    
    args = parser.parse_args()
    generate_sorted_pairs(args.R1, args.S1, args.M, args.N, args.output)