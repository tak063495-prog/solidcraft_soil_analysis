//! Experiment-only ILU(0) permutations. All Krylov vectors stay in original order.
use super::{CsrMatrix, CsrPattern};
use std::collections::VecDeque;
use std::sync::{Arc, OnceLock};

pub static ORDER: OnceLock<&'static str> = OnceLock::new();

pub fn permutation(pattern: &CsrPattern) -> Option<Vec<usize>> {
    let reverse = match *ORDER.get().unwrap() {
        "natural" => return None,
        "cm" => false,
        "rcm" => true,
        _ => unreachable!(),
    };
    let n = pattern.n;
    let degree = |i: &usize| (pattern.row_ptr[i + 1] - pattern.row_ptr[*i], *i);
    let mut seeds: Vec<_> = (0..n).collect();
    seeds.sort_unstable_by_key(degree);
    let mut seen = vec![false; n];
    let mut queue = VecDeque::new();
    let mut order = Vec::with_capacity(n);
    let mut next = Vec::new();
    for seed in seeds {
        if seen[seed] {
            continue;
        }
        seen[seed] = true;
        queue.push_back(seed);
        while let Some(i) = queue.pop_front() {
            order.push(i);
            next.clear();
            for &j in &pattern.columns[pattern.row_ptr[i]..pattern.row_ptr[i + 1]] {
                if !seen[j] {
                    seen[j] = true;
                    next.push(j);
                }
            }
            next.sort_unstable_by_key(degree);
            queue.extend(next.iter().copied());
        }
    }
    if reverse {
        order.reverse();
    }
    assert_eq!(order.len(), n);
    Some(order)
}

pub fn permute(a: &CsrMatrix, order: &[usize]) -> CsrMatrix {
    let p = &a.pattern;
    let n = p.n;
    assert_eq!(order.len(), n);
    let mut inverse = vec![n; n];
    for (new, &old) in order.iter().enumerate() {
        assert_eq!(inverse[old], n);
        inverse[old] = new;
    }
    let mut row_ptr = vec![0];
    let mut columns = Vec::with_capacity(p.columns.len());
    let mut diagonal = Vec::with_capacity(n);
    let mut values = Vec::with_capacity(a.values.len());
    let mut tmp = vec![];
    for (i, &old) in order.iter().enumerate() {
        tmp.clear();
        for k in p.row_ptr[old]..p.row_ptr[old + 1] {
            tmp.push((inverse[p.columns[k]], a.values[k]));
        }
        tmp.sort_unstable_by_key(|&(j, _)| j);
        for &(j, v) in &tmp {
            if i == j {
                diagonal.push(columns.len());
            }
            columns.push(j);
            values.push(v);
        }
        row_ptr.push(columns.len());
    }
    assert_eq!(diagonal.len(), n);
    assert_eq!(columns.len(), p.columns.len());
    let pattern = Arc::new(CsrPattern {
        n,
        row_ptr,
        columns,
        diagonal,
    });
    // Every stored entry of P A P^T must map back exactly, even explicit zeros.
    for (i, &old) in order.iter().enumerate() {
        let begin = pattern.row_ptr[i];
        let row = &pattern.columns[begin..pattern.row_ptr[i + 1]];
        for j in p.row_ptr[old]..p.row_ptr[old + 1] {
            let col = row.binary_search(&inverse[p.columns[j]]).unwrap();
            assert_eq!(values[begin + col].to_bits(), a.values[j].to_bits());
        }
    }
    CsrMatrix { pattern, values }
}
