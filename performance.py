"""Bounded per-session reuse. Private uploads never enter a global data cache."""
import hashlib,json,time
import streamlit as st

def fingerprint(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, default=str).encode()).hexdigest()

def session_value(stage, key, build):
    cache = st.session_state.setdefault("computed_views", {}); previous = cache.get(stage)
    if previous is not None and previous[0] == key: return previous[1]
    start = time.perf_counter(); value = build()
    cache[stage] = (key, value)  # Only the latest result of each fixed stage is kept.
    st.session_state.setdefault("compute_timings", {})[stage] = time.perf_counter() - start
    return value

def result_token(results):
    return [(id(r), len(r.data), r.normalized_counts.shape, r.sample_metadata.to_json()) for r in results]
