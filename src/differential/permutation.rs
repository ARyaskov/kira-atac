//! Deterministic blocks of labels for independent feature ranges.

use std::{sync::Arc, thread};

use super::{NormalizedSample, PermutationMethod, next_combination};
use crate::{Error, Result, resampling::PermutationRng};

const LABELS_PER_BLOCK: usize = 32;

pub(super) struct PermutationPlan {
    pub method: PermutationMethod,
    pub permutations: usize,
    pub seed: u64,
    pub group_sizes: [usize; 2],
}

impl PermutationPlan {
    fn count_block(
        &self,
        labels: &[Vec<bool>],
        samples: &[&[(usize, f64)]],
        start: usize,
        thresholds: &[f64],
        tails: &mut [usize],
        means: &mut [Vec<f64>; 2],
    ) {
        for assignment in labels {
            for sums in means.iter_mut() {
                sums.fill(0.0);
            }
            for (sample, &treated) in samples.iter().zip(assignment) {
                let sums = &mut means[usize::from(treated)];
                for &(row, value) in *sample {
                    sums[row - start] += value;
                }
            }
            let [control, treated] = &*means;
            for (((tail, &threshold), &a), &b) in
                tails.iter_mut().zip(thresholds).zip(control).zip(treated)
            {
                let delta = b / self.group_sizes[1] as f64 - a / self.group_sizes[0] as f64;
                *tail += usize::from(delta.abs() >= threshold);
            }
        }
    }

    pub(super) fn count(
        &self,
        values: &[NormalizedSample],
        thresholds: &[f64],
        workers: usize,
    ) -> Result<Vec<usize>> {
        let mut tails = vec![0; thresholds.len()];
        if tails.is_empty() {
            return Ok(tails);
        }
        let mut label_stream = Labels::new(self);
        if workers == 1 || tails.len() == 1 {
            let samples: Vec<_> = values.iter().map(Vec::as_slice).collect();
            let mut means = [vec![0.0; tails.len()], vec![0.0; tails.len()]];
            for block in &mut label_stream {
                self.count_block(&block, &samples, 0, thresholds, &mut tails, &mut means);
            }
            return Ok(tails);
        }
        let rows_per_worker = thresholds.len().div_ceil(workers);
        thread::scope(|scope| -> Result<()> {
            let mut senders = Vec::new();
            let mut jobs = Vec::new();
            for (worker, tail) in tails.chunks_mut(rows_per_worker).enumerate() {
                let start = worker * rows_per_worker;
                let stop = start + tail.len();
                let thresholds = &thresholds[start..stop];
                let samples: Vec<_> = values
                    .iter()
                    .map(|sample| {
                        let first = sample.partition_point(|&(row, _)| row < start);
                        let last = sample.partition_point(|&(row, _)| row < stop);
                        &sample[first..last]
                    })
                    .collect();
                let (sender, receiver) = std::sync::mpsc::sync_channel::<Arc<Vec<Vec<bool>>>>(1);
                senders.push(sender);
                jobs.push(scope.spawn(move || {
                    let mut means = [vec![0.0; tail.len()], vec![0.0; tail.len()]];
                    for block in receiver {
                        self.count_block(&block, &samples, start, thresholds, tail, &mut means);
                    }
                }));
            }
            for block in &mut label_stream {
                let block = Arc::new(block);
                for sender in &senders {
                    sender.send(Arc::clone(&block)).map_err(|_| {
                        Error::Invalid("differential permutation worker stopped".into())
                    })?;
                }
            }
            drop(senders);
            for job in jobs {
                job.join().map_err(|_| {
                    Error::Invalid("differential permutation worker panicked".into())
                })?;
            }
            Ok(())
        })?;
        Ok(tails)
    }
}

struct Labels<'a> {
    plan: &'a PermutationPlan,
    iteration: usize,
    selected: Vec<usize>,
    samples: Vec<usize>,
    rng: PermutationRng,
}

impl<'a> Labels<'a> {
    fn new(plan: &'a PermutationPlan) -> Self {
        Self {
            plan,
            iteration: 0,
            selected: (0..plan.group_sizes[1]).collect(),
            samples: (0..plan.group_sizes.iter().sum()).collect(),
            rng: PermutationRng(plan.seed),
        }
    }
}

impl Iterator for Labels<'_> {
    type Item = Vec<Vec<bool>>;

    fn next(&mut self) -> Option<Self::Item> {
        let size = (self.plan.permutations - self.iteration).min(LABELS_PER_BLOCK);
        if size == 0 {
            return None;
        }
        let mut batch = Vec::with_capacity(size);
        for _ in 0..size {
            let mut labels = vec![false; self.samples.len()];
            match self.plan.method {
                PermutationMethod::Exact => {
                    if self.iteration > 0 {
                        next_combination(&mut self.selected, labels.len());
                    }
                    for &column in &self.selected {
                        labels[column] = true;
                    }
                }
                PermutationMethod::MonteCarlo => {
                    for index in 0..self.plan.group_sizes[1] {
                        let swap = index + self.rng.below(self.samples.len() - index);
                        self.samples.swap(index, swap);
                        labels[self.samples[index]] = true;
                    }
                }
            }
            self.iteration += 1;
            batch.push(labels);
        }
        Some(batch)
    }
}
