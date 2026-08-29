import argparse
import glob
import re
import sys

def parse_output_file(filepath):
    """Parses a single optimization output file to extract m, n, l, and runtime."""
    m, n, l_val, runtime = None, None, None, None
    
    # Regular expressions to match the specific output lines
    re_params = re.compile(r"Parameters\s*:\s*m\s*=\s*(\d+),\s*n\s*=\s*(\d+)")
    re_lval   = re.compile(r"l\(\d+,\s*\d+\)\s+\(1 / mu\)\s*:\s+([0-9\.]+)")
    re_time   = re.compile(r"Total Elapsed Time\s*:\s+([0-9\.]+)\s*s")

    try:
        with open(filepath, 'r') as f:
            for line in f:
                if not m or not n:
                    match_params = re_params.search(line)
                    if match_params:
                        m = int(match_params.group(1))
                        n = int(match_params.group(2))
                
                if not l_val:
                    match_lval = re_lval.search(line)
                    if match_lval:
                        l_val = float(match_lval.group(1))
                        
                if not runtime:
                    match_time = re_time.search(line)
                    if match_time:
                        runtime = float(match_time.group(1))
                        
    except Exception as e:
        print(f"Error reading {filepath}: {e}", file=sys.stderr)
        return None

    # Only return if we successfully parsed all required fields
    if m is not None and n is not None and l_val is not None and runtime is not None:
        return (m, n, l_val, runtime)
    else:
        print(f"Warning: Incomplete data in {filepath}. Skipping.", file=sys.stderr)
        return None

def main():
    parser = argparse.ArgumentParser(
        description="Compile optimization run outputs into a single aligned summary file."
    )
    parser.add_argument(
        "-o", "--output", 
        type=str, 
        required=True, 
        help="The name of the output summary file"
    )
    parser.add_argument(
        "input_files", 
        nargs="+", 
        help="List of input file paths (supports wildcards like *.out)"
    )
    
    args = parser.parse_args()

    results = []
    
    for filepath in args.input_files:
        data = parse_output_file(filepath)
        if data:
            results.append(data)
            
    # Sort results primarily by m, then by n
    results.sort(key=lambda x: (x[0], x[1]))

    with open(args.output, 'w') as out_f:
        # Optional Header
        header = f"{'m':>3} {'n':>3} {'l(m,n)':>22} {'l(m,n)^2':>22} {'runtime (s)':>12}"
        out_f.write(header + "\n")
        out_f.write("-" * len(header) + "\n")
        
        for m, n, l_val, runtime in results:
            l_squared = l_val ** 2
            
            # Formatting:
            # >3d      : 3-character wide integer, right justified
            # >22.16f  : 22-character wide float, 16 decimal places, right justified
            # >12.3f   : 12-character wide float, 3 decimal places, right justified
            line = f"{m:>3d} {n:>3d} {l_val:>22.16f} {l_squared:>22.16f} {runtime:>12.3f}"
            out_f.write(line + "\n")
            
    print(f"Successfully compiled {len(results)} files into '{args.output}'.")

if __name__ == "__main__":
    main()