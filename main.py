import json
import math
import os
import statistics
import sys

def classify_vibration(data):
    try:
        timestamps = data.get("timestamps", [])
        values = data.get("values", [])
        
        if not timestamps or not values or len(timestamps) != len(values):
            return {"label": "no_change", "onset_time": None}
            
        n = len(timestamps)
        # Ensure finite positive amplitudes
        valid_indices = []
        for i in range(n):
            t = timestamps[i]
            v = values[i]
            if isinstance(t, (int, float)) and isinstance(v, (int, float)):
                if math.isfinite(t) and math.isfinite(v) and v > 0:
                    valid_indices.append(i)
                    
        if len(valid_indices) < 4:
            return {"label": "insufficient_data", "onset_time": None}
            
        timestamps = [timestamps[i] for i in valid_indices]
        values = [values[i] for i in valid_indices]
        n = len(timestamps)
        
        z = [math.log10(v) for v in values]
        
        # 1. FLOOR READINGS
        # Sort indices by z
        sorted_z_indices = sorted(range(n), key=lambda i: z[i])
        
        floor_indices_set = set()
        
        # Find first gap > 0.30 between consecutive sorted values, with at least 2 below
        best_gap_idx = -1
        for idx in range(2, n):
            gap = z[sorted_z_indices[idx]] - z[sorted_z_indices[idx-1]]
            if gap > 0.30:
                best_gap_idx = idx
                break
                
        low_indices = []
        high_indices = []
        
        if best_gap_idx != -1:
            low_indices = sorted_z_indices[:best_gap_idx]
            high_indices = sorted_z_indices[best_gap_idx:]
        else:
            # Second pass
            best_sec_gap = 0
            best_sec_idx = -1
            overall_median_z = statistics.median(z)
            for idx in range(1, n):
                gap = z[sorted_z_indices[idx]] - z[sorted_z_indices[idx-1]]
                upper_val = z[sorted_z_indices[idx]]
                if 0.15 < gap <= 0.30 and upper_val < overall_median_z:
                    if gap > best_sec_gap:
                        best_sec_gap = gap
                        best_sec_idx = idx
            if best_sec_idx != -1:
                low_indices = sorted_z_indices[:best_sec_idx]
                high_indices = sorted_z_indices[best_sec_idx:]
                
        if low_indices and high_indices:
            low_vals = [values[i] for i in low_indices]
            high_vals = [values[i] for i in high_indices]
            med_low = statistics.median(low_vals)
            med_high = statistics.median(high_vals)
            ratio = med_high / med_low if med_low > 0 else float('inf')
            
            # Interleaving fraction
            # Share of low readings whose immediate time-neighbours (previous and next reading in time order) are both high readings
            low_set = set(low_indices)
            interleaved_count = 0
            for li in low_indices:
                if 0 < li < n - 1:
                    if (li - 1) not in low_set and (li + 1) not in low_set:
                        interleaved_count += 1
                elif li == 0:
                    if n > 1 and 1 not in low_set:
                        interleaved_count += 1
                elif li == n - 1:
                    if n > 1 and (n - 2) not in low_set:
                        interleaved_count += 1
            interleaving = interleaved_count / len(low_indices) if low_indices else 0.0
            
            is_floor = False
            if best_gap_idx != -1:
                if ratio > 8 or interleaving >= 0.30:
                    is_floor = True
            else:
                if interleaving >= 0.30 or (ratio > 8 and len(low_indices) < 0.25 * n):
                    is_floor = True
                    
            if is_floor:
                floor_indices_set = set(low_indices)
                
        active_indices = [i for i in range(n) if i not in floor_indices_set]
        
        # 2. GLITCHES (for level estimation only)
        # For each active reading, take log-values of up to two active neighbours on each side (excluding itself)
        glitch_indices_set = set()
        for i_idx, i in enumerate(active_indices):
            neighbour_z = []
            # look left (up to 2 active)
            count = 0
            curr = i_idx - 1
            while curr >= 0 and count < 2:
                neighbour_z.append(z[active_indices[curr]])
                curr -= 1
                count += 1
            # look right (up to 2 active)
            count = 0
            curr = i_idx + 1
            while curr < len(active_indices) and count < 2:
                neighbour_z.append(z[active_indices[curr]])
                curr += 1
                count += 1
                
            if neighbour_z:
                med_neigh = statistics.median(neighbour_z)
                if abs(z[i] - med_neigh) > 0.45:
                    glitch_indices_set.add(i)
                    
        clean_indices = [i for i in active_indices if i not in glitch_indices_set]
        
        # 3. INSUFFICIENT DATA, rules A and B
        if len(active_indices) < 15:
            return {"label": "insufficient_data", "onset_time": None}
        if timestamps[active_indices[-1]] - timestamps[active_indices[0]] < 14:
            return {"label": "insufficient_data", "onset_time": None}
        if len(clean_indices) < 7:
            return {"label": "insufficient_data", "onset_time": None}
            
        clean_z = [z[i] for i in clean_indices]
        B = statistics.median(clean_z)
        
        # sm5[i] = median of clean log-values over the window [i-2, i+2] (truncated at the ends)
        m_clean = len(clean_indices)
        sm5 = []
        for idx in range(m_clean):
            start = max(0, idx - 2)
            end = min(m_clean, idx + 3)
            sm5.append(statistics.median(clean_z[start:end]))
            
        # Collect maximal runs of indices where sm5 > B + 0.12
        runs = []
        in_run = False
        run_start = 0
        for idx in range(m_clean):
            if sm5[idx] > B + 0.12:
                if not in_run:
                    in_run = True
                    run_start = idx
            else:
                if in_run:
                    runs.append((run_start, idx - 1))
                    in_run = False
        if in_run:
            runs.append((run_start, m_clean - 1))
            
        best_spike_run = None
        max_peak = -float('inf')
        
        for a, b in runs:
            # (i) count readings in run with clean log-value > B + 0.08; require >= 3 spanning >= 1.5 days
            sub_clean_indices = clean_indices[a:b+1]
            sub_z = clean_z[a:b+1]
            high_count_indices = [k for k in range(len(sub_z)) if sub_z[k] > B + 0.08]
            if len(high_count_indices) < 3:
                continue
            span_i = timestamps[sub_clean_indices[high_count_indices[-1]]] - timestamps[sub_clean_indices[high_count_indices[0]]]
            if span_i < 1.5:
                continue
                
            # (ii) require at least 6 clean readings before a, spanning at least 10 days from first clean to reading just before a
            if a < 6:
                continue
            span_ii = timestamps[clean_indices[a-1]] - timestamps[clean_indices[0]]
            if span_ii < 10:
                continue
                
            # (iii) require at least 7 clean readings from a onward, spanning at least 14 days from first run reading to last clean reading
            if m_clean - a < 7:
                continue
            span_iii = timestamps[clean_indices[-1]] - timestamps[clean_indices[a]]
            if span_iii < 14:
                continue
                
            # (iv) require max(sm5[a..b]) - B >= 0.15
            peak = max(sm5[a:b+1]) - B
            if peak < 0.15:
                continue
                
            # (v) recovery: clean readings after b must number at least 5 and span at least 2 days, and |median(recovery) - median(pre-run)| <= 0.10
            if m_clean - 1 - b < 5:
                continue
            recovery_indices = clean_indices[b+1:]
            span_v = timestamps[recovery_indices[-1]] - timestamps[recovery_indices[0]]
            if span_v < 2:
                continue
            med_recovery = statistics.median([z[i] for i in recovery_indices])
            med_pre = statistics.median([z[i] for i in clean_indices[:a]])
            if abs(med_recovery - med_pre) > 0.10:
                continue
                
            if peak > max_peak:
                max_peak = peak
                best_spike_run = (a, b)
                
        if best_spike_run is not None:
            a, b = best_spike_run
            med_recovery = statistics.median([z[i] for i in clean_indices[b+1:]])
            med_pre = statistics.median([z[i] for i in clean_indices[:a]])
            if med_recovery - med_pre <= 0.15:
                # onset = midpoint between clean timestamp just before a and clean timestamp at a
                onset = (timestamps[clean_indices[a-1]] + timestamps[clean_indices[a]]) / 2.0
                return {"label": "spike_recovery", "onset_time": onset}
                
        # 5. STEP / RISE (single split)
        nbins = max(8, min(60, m_clean // 8))
        best_d = -float('inf')
        best_j = -1
        
        # Build the bins once (bin b covers clean indices
        # [round(b*m/nbins), round((b+1)*m/nbins))); the boundary scan below
        # reuses them instead of rebuilding every median per boundary.
        bin_medians = []
        bin_counts = []
        bin_first_ts = []
        bin_last_ts = []
        for b_idx in range(nbins):
            start_idx = round(b_idx * m_clean / nbins)
            end_idx = round((b_idx + 1) * m_clean / nbins)
            if start_idx >= end_idx:
                break
            b_subset = clean_z[start_idx:end_idx]
            bin_medians.append(statistics.median(b_subset))
            bin_counts.append(end_idx - start_idx)
            bin_first_ts.append(timestamps[clean_indices[start_idx]])
            bin_last_ts.append(timestamps[clean_indices[end_idx - 1]])
        nbins = len(bin_medians)

        for j in range(1, nbins):
            pre_count = sum(bin_counts[:j])
            post_count = sum(bin_counts[j:])
            pre_span = bin_last_ts[j-1] - bin_first_ts[0]
            post_span = bin_last_ts[-1] - bin_first_ts[j]

            if pre_count >= 6 and post_count >= 7 and pre_span >= 10 and post_span >= 14:
                d = statistics.median(bin_medians[j:]) - statistics.median(bin_medians[:j])
                if d > best_d:
                    best_d = d
                    best_j = j
                    
        if best_d >= 0.065 and best_j != -1:
            k_clean_idx = round(best_j * m_clean / nbins)
            if k_clean_idx < m_clean:
                pre_med = statistics.median(clean_z[:k_clean_idx])
                post_med = statistics.median(clean_z[k_clean_idx:])
                if post_med - pre_med >= 0.065:
                    # Refine onset by walking BACKWARD from last clean reading
                    # tr5[i] = median of clean log-values over [i-4, i] (trailing 5)
                    tr5 = []
                    for idx in range(m_clean):
                        start = max(0, idx - 4)
                        tr5.append(statistics.median(clean_z[start:idx+1]))
                        
                    pre_split_z = clean_z[:k_clean_idx]
                    sorted_pre_z = sorted(pre_split_z)
                    b0_idx = int(0.60 * len(sorted_pre_z))
                    b0 = statistics.median(sorted_pre_z[:max(1, b0_idx)])
                    
                    pre_split_tr5 = tr5[:k_clean_idx]
                    sorted_pre_tr5 = sorted(pre_split_tr5)
                    kept_tr5_len = int(0.75 * len(sorted_pre_tr5))
                    kept_tr5 = sorted_pre_tr5[:max(1, kept_tr5_len)]
                    env_idx = min(len(kept_tr5) - 1, int(0.85 * len(kept_tr5)))
                    env = kept_tr5[env_idx]
                    
                    thr = max(b0 + 0.04, env + 0.01)
                    
                    last_above = None
                    below = 0
                    for idx in range(m_clean - 1, -1, -1):
                        if tr5[idx] > thr:
                            below = 0
                            last_above = idx
                        else:
                            below += 1
                            if below >= 3:
                                break

                    if last_above is None or last_above == 0:
                        onset = timestamps[clean_indices[k_clean_idx]]
                    else:
                        onset = (timestamps[clean_indices[last_above - 1]] + timestamps[clean_indices[last_above]]) / 2.0
                        
                    # Confirm conditions around onset
                    # clean readings strictly before onset must number >= 6 and span >= 10 days
                    # those at/after onset must number >= 7 and span >= 14 days
                    before_onset_indices = [i for i in clean_indices if timestamps[i] < onset]
                    after_onset_indices = [i for i in clean_indices if timestamps[i] >= onset]
                    
                    if (len(before_onset_indices) >= 6 and 
                        (timestamps[before_onset_indices[-1]] - timestamps[before_onset_indices[0]] >= 10) and
                        len(after_onset_indices) >= 7 and
                        (timestamps[after_onset_indices[-1]] - timestamps[after_onset_indices[0]] >= 14)):
                        
                        # Classify rise vs step
                        post_onset_early = [z[i] for i in after_onset_indices if timestamps[i] <= onset + 12]
                        if len(post_onset_early) < 4:
                            post_onset_early = [z[i] for i in after_onset_indices[:7]]
                        early = statistics.median(post_onset_early)
                        
                        late = statistics.median([z[i] for i in clean_indices[-7:]])
                        
                        if late - early > 0.08:
                            return {"label": "sustained_rise", "onset_time": onset}
                        else:
                            return {"label": "step_stable", "onset_time": onset}
                            
        # 6. TAIL RULE C
        for k in (5, 4, 3, 2):
            if m_clean - k < 10:
                continue
            tail_z = clean_z[-k:]
            pre_z = clean_z[:-k]
            med_tail = statistics.median(tail_z)
            min_tail = min(tail_z)
            med_pre = statistics.median(pre_z)
            last_tail_z = tail_z[-1]
            
            if med_tail > med_pre + 0.12 and min_tail > med_pre + 0.05 and last_tail_z > med_pre + 0.08:
                # t_last = last ACTIVE timestamp (including glitches, excluding floor)
                t_last = timestamps[active_indices[-1]]
                t_first_tail = timestamps[clean_indices[-k]]
                # t_last_pre = last active timestamp before t_first_tail
                active_before_tail = [timestamps[i] for i in active_indices if timestamps[i] < t_first_tail]
                if active_before_tail:
                    t_last_pre = active_before_tail[-1]
                    if t_last - (t_last_pre + t_first_tail) / 2.0 < 7:
                        return {"label": "insufficient_data", "onset_time": None}
                        
        return {"label": "no_change", "onset_time": None}
        
    except Exception:
        return {"label": "no_change", "onset_time": None}

def main():
    input_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    output_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    
    if not os.path.exists(output_dir):
        os.makedirs(output_dir, exist_ok=True)
        
    if not os.path.exists(input_dir):
        sys.exit(0)
        
    filenames = sorted([f for f in os.listdir(input_dir) if f.endswith(".in")])
    
    for filename in filenames:
        in_path = os.path.join(input_dir, filename)
        out_filename = filename[:-3] + ".out"
        out_path = os.path.join(output_dir, out_filename)
        
        try:
            with open(in_path, "r", encoding="utf-8") as f:
                data = json.load(f)
        except Exception:
            data = {}
            
        result = classify_vibration(data)
        
        try:
            with open(out_path, "w", encoding="utf-8") as f:
                f.write(json.dumps(result) + "\n")
        except Exception:
            pass

if __name__ == "__main__":
    main()