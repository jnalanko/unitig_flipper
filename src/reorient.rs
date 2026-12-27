//! Orientations of a set of sequences that leave few of them without a predecessor in the de
//! Bruijn graph of order k: a BFS that does not switch direction, in about 70 bytes per sequence
//! at the peak for k <= 33, and about 110 for larger k. The border (k-1)-mers are packed into
//! integers (or hashed, for k > 65) and sorted, the sequences themselves are not kept in memory,
//! and the edges are flat arrays.

use std::collections::VecDeque;

use rayon::prelude::*;

use crate::Orientation;

// Marks the last out-neighbour of a node in the target array.
const LAST: u64 = 1 << 63;
const NONE: u64 = u64::MAX;

// 2-bit code of an ASCII base; only ACGT (other characters would need byte keys).
fn code(c: u8) -> u64 {
    match c {
        b'A' => 0,
        b'C' => 1,
        b'G' => 2,
        b'T' => 3,
        _ => panic!("reorientation: character {:?} is not one of ACGT", c as char),
    }
}

// A key that stands for a (k-1)-mer: the (k-1)-mer packed into an integer, 2 bits per character
// (u64 for k - 1 <= 32, u128 for k - 1 <= 64), or its hash (Hashed) for longer ones.
trait Key: Copy + Ord + Send + Sync {
    fn new(s: &[u8]) -> Self;
    // The key of the reverse complement of the string of this key, which has length l.
    fn rc(self, l: usize) -> Self;
}

macro_rules! impl_packed {
    ($t:ty) => {
        impl Key for $t {
            // The first character in the highest bits.
            fn new(s: &[u8]) -> Self {
                s.iter().fold(0, |x, &c| (x << 2) | code(c) as $t)
            }
            // For l <= BITS / 2 (complement: c -> 3 - c).
            fn rc(self, l: usize) -> Self {
                if l == 0 {
                    return 0;
                }
                let r = (!self).reverse_bits();
                // reverse_bits reversed the bits inside each 2-bit group too; swap them back.
                let m = <$t>::MAX / 3; // 0x5555...
                let r = ((r >> 1) & m) | ((r & m) << 1);
                r >> (Self::BITS as usize - 2 * l)
            }
        }
    };
}
impl_packed!(u64);
impl_packed!(u128);

// The 64-bit hashes of a string and of its reverse complement, for strings of any length. Two
// different strings have the same key with a negligible probability; this would only add an edge
// that is not in the graph, i.e. possibly give a worse orientation.
#[derive(Copy, Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct Hashed(u64, u64);

impl Key for Hashed {
    fn new(s: &[u8]) -> Self {
        Hashed(hash(s.iter().map(|&c| code(c))), hash(s.iter().rev().map(|&c| 3 - code(c))))
    }
    fn rc(self, _l: usize) -> Self {
        Hashed(self.1, self.0)
    }
}

// A hash of a string of 2-bit codes, 32 characters at a time. The same on every run and platform.
// Only for comparing strings of the same length (the last word is not marked as partial).
fn hash(codes: impl Iterator<Item = u64>) -> u64 {
    // The finalizer of MurmurHash3
    fn mix(mut x: u64) -> u64 {
        x = (x ^ (x >> 33)).wrapping_mul(0xff51afd7ed558ccd);
        x = (x ^ (x >> 33)).wrapping_mul(0xc4ceb9fe1a85ec53);
        x ^ (x >> 33)
    }
    let mut h = 0_u64;
    let mut word = 0_u64;
    let mut n = 0; // Characters in word
    for c in codes {
        word = (word << 2) | c;
        n += 1;
        if n == 32 {
            h = mix(h.wrapping_add(0x9e3779b97f4a7c15) ^ word);
            word = 0;
            n = 0;
        }
    }
    mix(h.wrapping_add(0x9e3779b97f4a7c15) ^ word)
}

/// The orientation of each sequence of `input` (ACGT only, each at least k - 1 long). Node v < n is
/// sequence v as it is and node v + n its reverse complement; there is an edge from v to w if the
/// last (k-1)-mer of v is the first (k-1)-mer of w. From every sequence not visited yet, in order,
/// a BFS goes forward, and another one backward, and every sequence gets the orientation in which
/// it is first visited. The out-neighbours of a node are visited in increasing order. The border
/// (k-1)-mers are packed into u64 for k <= 33 and into u128 for k <= 65 (twice the memory of the
/// sort); for larger k they are hashed to 128 bits, and the result is the same unless two different
/// (k-1)-mers collide.
pub(crate) fn optimize_unitig_orientation<'a, SS: crate::SeqStream<'a>>(input: SS, k: usize, n_threads: usize) -> Vec<Orientation> {
    assert!(k >= 2, "k must be at least 2");
    match k - 1 {
        0..=32 => orient::<u64, _>(input, k, n_threads),
        33..=64 => orient::<u128, _>(input, k, n_threads),
        _ => orient::<Hashed, _>(input, k, n_threads),
    }
}

// Rayon parallel sort can run into stack overflows with huge sorts, so the threads get a larger stack.
fn big_stack_rayon_thread_pool(n_threads: usize) -> rayon::ThreadPool {
    rayon::ThreadPoolBuilder::new().num_threads(n_threads).stack_size(1 << 23).build().unwrap()
}

fn orient<'a, K: Key, SS: crate::SeqStream<'a>>(mut input: SS, k: usize, n_threads: usize) -> Vec<Orientation> {
    let l = k - 1;
    log::info!("Reading the border (k-1)-mers");
    let mut borders = Vec::<(K, K)>::new(); // Keys of the (first, last) (k-1)-mer of each sequence
    while let Some(seq) = input.stream_next() {
        assert!(seq.len() >= l, "reorientation: a sequence is shorter than k - 1");
        borders.push((K::new(&seq[..l]), K::new(&seq[seq.len() - l..])));
    }
    let n = borders.len();
    let (first_out, targets) = big_stack_rayon_thread_pool(n_threads).install(|| {
        let start = |v: usize| if v < n { borders[v].0 } else { borders[v - n].1.rc(l) };
        let end = |v: usize| if v < n { borders[v].1 } else { borders[v - n].0.rc(l) };

        log::info!("Sorting the {} nodes by their first (k-1)-mer", 2 * n);
        let mut by_start: Vec<(K, u64)> = (0..2 * n).into_par_iter().map(|v| (start(v), v as u64)).collect();
        by_start.par_sort_unstable();

        // The out-neighbours of v are the nodes w with start(w) = end(v): a range of by_start, which
        // starts at first_out[v] and ends at the target marked LAST.
        log::info!("Building the edges");
        let first_out: Vec<u64> = (0..2 * n).into_par_iter().map(|v| {
            let key = end(v);
            let i = by_start.partition_point(|&(s, _)| s < key);
            if i < by_start.len() && by_start[i].0 == key { i as u64 } else { NONE }
        }).collect();
        drop(borders);
        let targets: Vec<u64> = (0..2 * n).into_par_iter().map(|j| {
            let last = j + 1 == by_start.len() || by_start[j + 1].0 != by_start[j].0;
            by_start[j].1 | if last { LAST } else { 0 }
        }).collect();
        drop(by_start);
        (first_out, targets)
    });

    log::info!("Choosing the orientations");
    let mut orientations = vec![Orientation::Forward; n];
    let mut visited = vec![false; n];
    let mut queue = VecDeque::<usize>::new();
    // BFS from root forward (or backward: forward from its reverse complement), without switching
    // direction. The forward search visits a tree of nodes such that each root-to-leaf path is a
    // sequence of unitigs that can be merged left to right in the orientations chosen.
    let mut bfs = |root: usize, forward: bool, orientations: &mut [Orientation], visited: &mut [bool]| {
        queue.clear();
        queue.push_back(if forward { root } else { (root + n) % (2 * n) });
        while let Some(v) = queue.pop_front() {
            if visited[v % n] {
                continue;
            }
            visited[v % n] = true;
            orientations[v % n] = if forward == (v < n) { Orientation::Forward } else { Orientation::Reverse };
            let mut j = first_out[v];
            if j == NONE {
                continue;
            }
            loop {
                let t = targets[j as usize];
                queue.push_back((t & !LAST) as usize);
                if t & LAST != 0 {
                    break;
                }
                j += 1;
            }
        }
    };
    for v in 0..n {
        if !visited[v] {
            bfs(v, true, &mut orientations, &mut visited); // Visits v
            visited[v] = false;
            bfs(v, false, &mut orientations, &mut visited); // Visits v again
        }
    }
    orientations
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::HashSet;
    use rand::seq::SliceRandom;
    use rand::{Rng, SeedableRng};
    use rand::rngs::StdRng;

    fn random_dna(rng: &mut StdRng, len: usize) -> Vec<u8> {
        (0..len).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect()
    }

    fn orient_with<K: Key>(seqs: &[Vec<u8>], k: usize) -> Vec<Orientation> {
        orient::<K, _>(seqs.iter().map(|s| s.as_slice()), k, 3)
    }

    // The number of sequences without a predecessor, in the orientations chosen for them.
    fn n_sources(seqs: &[Vec<u8>], k: usize) -> usize {
        let orientations = optimize_unitig_orientation(seqs.iter().map(|s| s.as_slice()), k, 3);
        assert_eq!(orientations.len(), seqs.len());
        let mut seqs = seqs.to_vec();
        for (s, &ori) in seqs.iter_mut().zip(&orientations) {
            if ori == Orientation::Reverse {
                jseqio::reverse_complement_in_place(s);
            }
        }
        let ends: HashSet<&[u8]> = seqs.iter().map(|s| &s[s.len() - (k - 1)..]).collect();
        seqs.iter().filter(|s| !ends.contains(&s[..k - 1])).count()
    }

    #[test]
    fn rc_key_matches_reverse_complement() {
        let mut rng = StdRng::seed_from_u64(1);
        for l in (0..=64).chain([65, 95, 96, 97, 128, 254]) {
            for _ in 0..20 {
                let s = random_dna(&mut rng, l);
                let mut r = s.clone();
                jseqio::reverse_complement_in_place(&mut r);
                if l <= 32 {
                    assert_eq!(u64::new(&s).rc(l), u64::new(&r), "{}", String::from_utf8_lossy(&s));
                }
                if l <= 64 {
                    assert_eq!(u128::new(&s).rc(l), u128::new(&r), "{}", String::from_utf8_lossy(&s));
                }
                assert_eq!(Hashed::new(&s).rc(l), Hashed::new(&r), "{}", String::from_utf8_lossy(&s));
            }
        }
    }

    // o--\          /--o
    //     >--------<
    // o--/          \--o
    // Starting from the middle, in reverse, so that the search has to go both ways.
    #[test]
    fn branches_on_both_sides() {
        let mut rng = StdRng::seed_from_u64(123);
        for k in [10, 40, 100] {
            let g = random_dna(&mut rng, 3 * k);
            let change = |c: u8| if c == b'A' { b'C' } else { b'A' };
            let s1 = g[..k].to_vec();
            let mut s2 = s1.clone();
            s2[0] = change(s2[0]);
            let mut middle = g[1..k + 1].to_vec();
            jseqio::reverse_complement_in_place(&mut middle);
            let middle2 = g[2..2 * k].to_vec();
            let s3 = g[k + 1..2 * k + 1].to_vec();
            let mut s4 = s3.clone();
            s4[k - 1] = change(s4[k - 1]);
            assert_eq!(n_sources(&[middle, s1, s2, middle2, s3, s4], k), 2, "k = {}", k);
        }
    }

    // A random genome cut into pieces that overlap by k - 1, in random orientations and order:
    // only the piece at one end has no predecessor.
    #[test]
    fn pieces_of_a_genome_link_up() {
        let mut rng = StdRng::seed_from_u64(7);
        for k in [21, 32, 33, 34, 65, 66, 67, 97, 100, 255] {
            let genome = random_dna(&mut rng, 20_000);
            let mut seqs = Vec::<Vec<u8>>::new();
            let mut i = 0;
            while i + k <= genome.len() {
                let len = rng.gen_range(k..k + 20).min(genome.len() - i);
                let mut s = genome[i..i + len].to_vec();
                if rng.gen_bool(0.5) {
                    jseqio::reverse_complement_in_place(&mut s);
                }
                seqs.push(s);
                i += len - (k - 1);
            }
            seqs.shuffle(&mut rng);
            assert_eq!(n_sources(&seqs, k), 1, "k = {}", k);
        }
    }

    // The packed and the hashed keys give the same orientations. Pieces of random genomes, in random
    // orientations, overlapping by k - 1 or not, with random substitutions: many shared and
    // branching borders, including palindromic ones for small even k - 1.
    #[test]
    fn all_keys_give_the_same_orientations() {
        let mut rng = StdRng::seed_from_u64(42);
        for k in [2, 3, 4, 5, 7, 12, 31, 33, 34, 35, 63, 65] {
            for round in 0..20 {
                let genome = random_dna(&mut rng, 300 + 50 * round);
                let mut seqs = Vec::<Vec<u8>>::new();
                let mut i = 0;
                while i + k <= genome.len() {
                    let len = rng.gen_range(k - 1..k + 20).min(genome.len() - i);
                    let mut s = genome[i..i + len].to_vec();
                    if rng.gen_bool(0.1) {
                        let p = rng.gen_range(0..s.len());
                        s[p] = b"ACGT"[rng.gen_range(0..4)];
                    }
                    if rng.gen_bool(0.5) {
                        jseqio::reverse_complement_in_place(&mut s);
                    }
                    seqs.push(s);
                    i += (len + 1).saturating_sub(k).max(1) + if rng.gen_bool(0.2) { 3 } else { 0 };
                }
                let hashed = orient_with::<Hashed>(&seqs, k);
                assert_eq!(orient_with::<u128>(&seqs, k), hashed, "k = {}, round {}", k, round);
                if k <= 33 {
                    assert_eq!(orient_with::<u64>(&seqs, k), hashed, "k = {}, round {}", k, round);
                }
            }
        }
    }

    #[test]
    fn no_sequences() {
        for k in [31, 65, 100] {
            assert_eq!(n_sources(&[], k), 0);
        }
    }
}
