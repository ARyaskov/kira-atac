mod cli;
use cli::*;
mod workflows;
use workflows::*;
mod reference_context;
use reference_context::*;
mod limits;
mod publication;
use clap::{Args, Parser, Subcommand, ValueEnum};
use flate2::{Compression, write::GzEncoder};
use kira_atac::{
    Error, Hardware, Result,
    alignment::{self, AlignmentOptions},
    annotation,
    barcode::{BarcodeWhitelist, Correction},
    cache::{Cache, CacheMetadata, FragmentRef},
    coverage::{self, CoverageMode, CoverageOptions},
    differential::{self, DifferentialOptions},
    external_sort,
    fragment::{CoordinateState, Fragment, FragmentReader, buffered_input},
    gene_activity::{self, ActivityRegion},
    matrix::{self, CountingStrategy, MatrixOptions},
    motifs::{self, MotifOccurrence},
    multi_sample,
    normalization::{self, LsiOptions, TfidfMethod, TfidfOptions, TfidfParameters},
    peaks::{self, PeakOptions},
    provenance::Deduplication,
    pseudobulk::{self, Metadata},
    qc::{self, QcOptions, TssIndex, TssOptions},
    reference::{self, Identity},
};
use publication::{Batch, output, write_directory};
use std::{
    fs::{self, File},
    io::{self, BufRead, BufWriter, Write},
    path::{Path, PathBuf},
    process::ExitCode,
};

fn invalid(message: impl Into<String>) -> Error {
    Error::Invalid(message.into())
}

fn input(path: &Path) -> Result<Box<dyn BufRead>> {
    if path == Path::new("-") {
        buffered_input(io::stdin())
    } else {
        buffered_input(File::open(path)?)
    }
}

fn records(path: &Path) -> Result<impl Iterator<Item = Result<Fragment>>> {
    FragmentReader::new(input(path)?)
}

impl StreamOptions {
    fn import(
        &self,
        path: &Path,
        source: &Path,
        meta: &CacheMetadata,
        sizes: Option<&[(String, u64)]>,
        identity: Option<&Identity>,
        deduplication: Deduplication,
    ) -> Result<()> {
        let lengths = sizes.map(|s| {
            s.iter()
                .map(|(c, n)| (c.as_str(), *n))
                .collect::<std::collections::HashMap<_, _>>()
        });
        let stream = records(source)?.map(|item| {
            let f = item?;
            if let Some(lengths) = &lengths
                && lengths.get(f.contig.as_str()).is_none_or(|&n| f.end > n)
            {
                return Err(invalid(format!(
                    "fragment {}:{}-{} outside genome sizes",
                    f.contig, f.start, f.end
                )));
            }
            Ok(f)
        });
        Cache::write_declared(
            path,
            meta,
            stream,
            identity,
            self.sort_memory,
            self.sorted,
            deduplication,
        )
    }
}

fn write_fragments(path: &Path, fragments: impl IntoIterator<Item = Fragment>) -> Result<()> {
    output(path, |writer| {
        for fragment in fragments {
            fragment.write_tsv(&mut *writer)?;
        }
        Ok(())
    })
}

fn sort_fragments(options: SortFiles, collapse: bool) -> Result<()> {
    let fragments = records(&options.files.input)?;
    output(&options.files.output, |writer| {
        external_sort::write_sorted(
            fragments,
            writer,
            options.run_bytes,
            options.temp_dir.as_deref(),
            collapse,
        )
    })
}

fn require_counts(
    matrix: &matrix::AccessibilityMatrix,
    grouped: bool,
    allow_legacy: bool,
) -> Result<()> {
    match matrix.provenance() {
        Some(p) if p.pseudobulk != grouped => Err(invalid(
            "matrix column type is incompatible with this analysis",
        )),
        Some(p) if p.reference.is_some() => Ok(()),
        _ if allow_legacy => {
            eprintln!("warning: unverified legacy count provenance");
            Ok(())
        }
        _ => Err(invalid(
            "missing ATAC count provenance. Use --allow-legacy only after checking source units and assembly",
        )),
    }
}

fn run(mut command: Command, resources: limits::ResourceLimits) -> Result<()> {
    resources.apply(&mut command)?;
    let limits = resources.read()?;
    match command {
        Command::Run(options) => run_workflow(*options, resources)?,
        Command::CallWells {
            input: path,
            empty_wells,
            out,
        } => {
            if path == empty_wells {
                return Err(invalid("separate target and control tables are required"));
            }
            write_directory(&out, |dest| {
                qc::call_wells(
                    input(&path)?,
                    input(&empty_wells)?,
                    dest,
                    limits.max_axis_len,
                )
            })?;
        }
        Command::CallCells {
            input: path,
            sizes,
            peaks,
            out,
            policy,
            barcode_counts,
        } => {
            write_directory(&out, |root| {
                let dest = root.join("qc");
                fs::create_dir(&dest)?;
                if barcode_counts {
                    return qc::call_summary(input(&path)?, &policy, &dest, limits.max_axis_len);
                }
                let sizes = matrix::read_genome_sizes(input(
                    &sizes.ok_or_else(|| Error::Invalid("missing sizes".into()))?,
                )?)?;
                let peaks = matrix::read_bed(input(
                    &peaks.ok_or_else(|| Error::Invalid("missing peaks".into()))?,
                )?)?;
                validate_feature_bounds(&peaks, &sizes)?;
                qc::call_stream_bounded(
                    records(&path)?,
                    &peaks,
                    &sizes,
                    &policy,
                    &dest,
                    limits.max_axis_len,
                )
            })?;
        }
        Command::Validate { input, cache } => {
            let mut count = 0u64;
            if cache {
                count = Cache::open(input)?.len() as u64;
            } else {
                for fragment in records(&input)? {
                    fragment?;
                    count += 1;
                    if count.is_multiple_of(4096) {
                        kira_atac::resources::check_rss()?;
                    }
                }
            }
            println!("valid fragment rows\t{count}");
        }
        Command::ImportFragments {
            deduplication,
            stream,
            files,
            sample,
            library,
            reference,
            reference_fasta,
            sizes,
            coordinates,
        } => {
            let sizes = sizes
                .map(|p| matrix::read_genome_sizes(input(&p)?))
                .transpose()?;
            let identity = sizes
                .as_ref()
                .map(|s| identify(s, reference_fasta.as_deref()))
                .transpose()?;
            stream.import(
                &files.output,
                &files.input,
                &CacheMetadata {
                    sample,
                    library,
                    reference,
                    coordinate_state: coordinates,
                },
                sizes.as_deref(),
                identity.as_ref(),
                deduplication,
            )?;
        }
        Command::IndexFragments { files, index } => {
            kira_atac::indexed::from_tsv(input(&files.input)?, &files.output, index)?
        }
        Command::ExportFragments { files, index } => {
            let cache = Cache::open(files.input)?;
            if let Some(index) = index {
                return kira_atac::indexed::from_cache(&cache, &files.output, index);
            }
            write_fragments(
                &files.output,
                cache.fragments().map(|record| record.to_owned()),
            )?;
        }
        Command::Inspect { input } => {
            let cache = Cache::open(input)?;
            let metadata = cache.metadata();
            println!(
                "sample\t{}\nlibrary\t{}\nreference\t{}\ncoordinates\t{}\nfragment_rows\t{}",
                metadata.sample,
                metadata.library,
                metadata.reference,
                metadata.coordinate_state,
                cache.len()
            );
            println!("deduplication\t{:?}", cache.deduplication());
            if let Some(id) = cache.identity() {
                println!("sizes_sha256\t{}", id.sizes());
                if let Some(hash) = id.sequence() {
                    println!("sequence_sha256\t{hash}");
                }
            }
        }
        Command::Query {
            files,
            contig,
            start,
            end,
            barcode,
            regions,
            barcodes,
        } => {
            let cache = Cache::open(files.input)?;
            if let Some(path) = regions.or(barcodes.clone()) {
                return output(&files.output, |writer| {
                    for line in input(&path)?.lines() {
                        let line = line?;
                        if line.is_empty() || line.starts_with('#') && barcodes.is_none() {
                            continue;
                        }
                        if barcodes.is_some() {
                            if line.contains('\t') {
                                return Err(invalid("expected one barcode per line"));
                            }
                            for f in cache.for_barcode(&line) {
                                f.to_owned().write_tsv(&mut *writer)?;
                            }
                        } else {
                            let feature = matrix::read_bed(line.as_bytes())?
                                .pop()
                                .ok_or_else(|| invalid("empty BED query"))?;
                            for f in cache.query(&feature.contig, feature.start, feature.end)? {
                                f.to_owned().write_tsv(&mut *writer)?;
                            }
                        }
                    }
                    Ok(())
                });
            }
            if let Some(barcode) = barcode {
                write_fragments(
                    &files.output,
                    cache.for_barcode(&barcode).map(|record| record.to_owned()),
                )?;
            } else if let (Some(contig), Some(start), Some(end)) = (contig, start, end) {
                write_fragments(
                    &files.output,
                    cache
                        .query(&contig, start, end)?
                        .map(|record| record.to_owned()),
                )?;
            } else {
                return Err(invalid("region query requires --contig, --start and --end"));
            }
        }
        Command::SortFragments(options) => sort_fragments(options, false)?,
        Command::Dedup(options) => sort_fragments(options, true)?,
        Command::FilterFragments {
            files,
            min_length,
            max_length,
            min_support,
        } => {
            if min_length > max_length || min_support == 0 {
                return Err(invalid("invalid fragment length or support bounds"));
            }
            let fragments = records(&files.input)?;
            output(&files.output, |writer| {
                for fragment in fragments {
                    let fragment = fragment?;
                    if (min_length..=max_length).contains(&(fragment.end - fragment.start))
                        && fragment.support >= min_support
                    {
                        fragment.write_tsv(&mut *writer)?;
                    }
                }
                Ok(())
            })?;
        }
        Command::BarcodeCorrect {
            files,
            whitelist,
            drop_unmatched,
        } => {
            let whitelist =
                BarcodeWhitelist::new(input(&whitelist)?.lines().collect::<io::Result<Vec<_>>>()?)?;
            let fragments = records(&files.input)?;
            output(&files.output, |writer| {
                for fragment in fragments {
                    let mut fragment = fragment?;
                    let (sequence, suffix) = fragment
                        .barcode
                        .find('-')
                        .map_or((fragment.barcode.as_str(), ""), |boundary| {
                            fragment.barcode.split_at(boundary)
                        });
                    match whitelist.correct(sequence) {
                        Correction::Exact(_) => {}
                        Correction::Corrected(corrected) => {
                            fragment.barcode = format!("{corrected}{suffix}");
                        }
                        _ if drop_unmatched => continue,
                        status => {
                            return Err(invalid(format!(
                                "barcode {}: {status:?}",
                                fragment.barcode
                            )));
                        }
                    }
                    fragment.write_tsv(&mut *writer)?;
                }
                Ok(())
            })?;
        }
        Command::Fragments {
            completion_manifest,
            policy,
            files,
            barcode_tag,
            bulk_barcode,
            min_mapq,
            tn5_shift,
            reference_fasta,
            exclude_marked_duplicates,
            min_length,
            max_length,
            max_pending_pairs,
        } => {
            let options = AlignmentOptions {
                barcode_tag,
                bulk_barcode,
                min_mapq,
                tn5_shift,
                reference_fasta,
                exclude_marked_duplicates,
                min_length,
                max_length,
                max_pending_pairs,
            };
            if let Some(path) = &policy.report
                && (path == &files.output || path.exists())
            {
                return Err(invalid(
                    "alignment report must use a separate new output path",
                ));
            }
            let mut batch = Batch::new(completion_manifest);
            let side = policy
                .report
                .as_deref()
                .map(|p| batch.stage(p))
                .transpose()?;
            let mut report = alignment::AlignmentReport::default();
            output(&batch.primary(&files.output)?, |writer| {
                report = alignment::write_alignments(&files.input, &options, &policy, writer)?;
                Ok(())
            })?;
            if let Some(path) = side {
                output(&path, |w| report.write_tsv(w))?;
            }
            batch.publish()?;
            eprintln!(
                "coordinate state: {}. Accepted pairs: {}. Unique fragments: {}. Unmatched records: {}.",
                options.coordinate_state(),
                report.accepted_pairs,
                report.unique_fragments,
                report.unmatched_records
            );
        }
        Command::Coverage {
            files,
            mode,
            weight_by_support,
        } => {
            let cache = Cache::open(files.input)?;
            let mode = match mode {
                CoverageKind::Fragment => CoverageMode::Fragment,
                CoverageKind::Insertion => CoverageMode::Insertion,
            };
            output(&files.output, |writer| {
                coverage::write_cache(
                    &cache,
                    CoverageOptions {
                        mode,
                        coordinates: cache.metadata().coordinate_state,
                        weight_by_support,
                    },
                    writer,
                )
            })?;
        }
        Command::UnifyPeaks { files, max_gap } => {
            let features = matrix::read_bed(input(&files.input)?)?;
            write_features(&files.output, &coverage::unify_peaks(&features, max_gap)?)?;
        }
        Command::CallPeaks {
            adjusted_fragments,
            design,
            input: path,
            sizes,
            out,
            bin_size,
            max_q,
            min_insertions,
        } => {
            let sizes = matrix::read_genome_sizes(input(&sizes)?)?;
            if adjusted_fragments {
                return output(&out, |writer| {
                    peaks::analyze_stream(
                        records(&path)?,
                        &sizes,
                        &PeakOptions {
                            bin_size,
                            max_q_value: max_q,
                            min_insertions,
                            coordinates: CoordinateState::Tn5Adjusted,
                        },
                        &design,
                        writer,
                    )
                });
            }
            let cache = Cache::open(path)?;
            checked_sizes(&cache, &sizes)?;
            match cache.deduplication() {
                Deduplication::Uncollapsed => {
                    return Err(invalid(
                        "collapse coordinate duplicates before peak calling",
                    ));
                }
                Deduplication::Unknown => eprintln!(
                    "warning: peak tests assume independent fragment rows, deduplication unknown"
                ),
                _ => {}
            }
            output(&out, |writer| {
                peaks::analyze(
                    &cache,
                    &sizes,
                    &PeakOptions {
                        bin_size,
                        max_q_value: max_q,
                        min_insertions,
                        coordinates: cache.metadata().coordinate_state,
                    },
                    &design,
                    writer,
                )
            })?;
        }
        Command::ConsensusPeaks {
            contig_aliases,
            input: sets,
            sizes,
            out,
            min_samples,
        } => {
            let aliases = ReferenceContext::read(contig_aliases.as_deref())?;
            let sizes = sizes
                .map(|path| matrix::read_genome_sizes(input(&path)?))
                .transpose()?;
            let mut sources = Vec::new();
            let mut seen = std::collections::HashSet::new();
            for set in &sets {
                let (sample, path) = set
                    .split_once('=')
                    .ok_or_else(|| invalid("each consensus input must be sample=path"))?;
                if path != "-" && !seen.insert(fs::canonicalize(path)?) {
                    return Err(invalid("reused consensus input"));
                }
                let peaks = aliases.features(Path::new(path))?;
                if let Some(sizes) = &sizes {
                    validate_feature_bounds(&peaks, sizes)?;
                }
                sources.push((sample, peaks));
            }
            let peaks = peaks::consensus_peaks(
                sources
                    .iter()
                    .map(|(sample, features)| (*sample, features.as_slice())),
                min_samples,
            )?;
            output(&out, |writer| {
                for peak in peaks {
                    writeln!(
                        writer,
                        "{}\t{}\t{}\t{}:{}-{}\t{}",
                        peak.contig,
                        peak.start,
                        peak.end,
                        peak.contig,
                        peak.start,
                        peak.end,
                        peak.sample_support
                    )?;
                }
                Ok(())
            })?;
        }
        Command::AnnotatePeaks {
            contig_aliases,
            input: path,
            genes,
            sizes,
            out,
            upstream,
        } => {
            let context = ReferenceContext::read(contig_aliases.as_deref())?;
            let features = context.features(&path)?;
            let sizes = matrix::read_genome_sizes(input(&sizes)?)?;
            let annotations =
                annotation::annotate(&features, context.bed6(&genes)?, &sizes, upstream)?;
            output(&out, |writer| annotation::write_tsv(&annotations, writer))?;
        }
        Command::GeneActivity {
            scoring,
            contig_aliases,
            input: cache_path,
            genes,
            sizes,
            out,
            region,
            upstream,
            counting,
        } => {
            let cache = Cache::open(cache_path)?;
            let sizes = matrix::read_genome_sizes(input(&sizes)?)?;
            checked_sizes(&cache, &sizes)?;
            let region = match region {
                GeneRegion::GeneBody => ActivityRegion::GeneBody,
                GeneRegion::Promoter => ActivityRegion::Promoter,
                GeneRegion::GeneBodyPlusPromoter => ActivityRegion::GeneBodyAndPromoter,
            };
            let context = ReferenceContext::read(contig_aliases.as_deref())?;
            if scoring.enabled() {
                if counting != CountingStrategy::Insertion {
                    return Err(invalid(
                        "weighted gene activity requires --counting insertion",
                    ));
                }
                return write_directory(&out, |directory| {
                    let mut writer = BufWriter::new(File::create(directory.join("activity.mtx"))?);
                    let features = gene_activity::write_scores_with_reader(
                        &cache,
                        context.bed6(&genes)?,
                        &sizes,
                        region,
                        upstream,
                        &scoring,
                        &mut writer,
                        |path| context.bed6(path),
                    )?;
                    writer.flush()?;
                    write_features(&directory.join("gene_regions.bed"), &features)?;
                    output(&directory.join("activity_metadata.json"), |writer| {
                        scoring.write_metadata(writer, region, upstream)
                    })?;
                    output(&directory.join("barcodes.tsv"), |writer| {
                        for barcode in cache.barcode_names() {
                            writeln!(writer, "{barcode}")?;
                        }
                        Ok(())
                    })
                });
            }
            let features = gene_activity::regions(context.bed6(&genes)?, &sizes, region, upstream)?;
            check_regions(&cache, &features, "gene activity")?;
            let matrix = matrix::from_cache(
                &cache,
                &features,
                &MatrixOptions {
                    counting,
                    weight_by_support: false,
                    coordinates: cache.metadata().coordinate_state,
                },
                None,
                Default::default(),
            )?;
            write_directory(&out, |directory| {
                output(&directory.join("activity.mtx"), |writer| {
                    matrix.write_matrix_market(writer)
                })?;
                write_features(&directory.join("gene_regions.bed"), matrix.features())?;
                output(&directory.join("barcodes.tsv"), |writer| {
                    for barcode in matrix.barcodes() {
                        writeln!(writer, "{barcode}")?;
                    }
                    Ok(())
                })
            })?;
        }
        Command::FragmentStats(files) => {
            let mut lengths = std::collections::BTreeMap::<u64, (u64, u64)>::new();
            for fragment in records(&files.input)? {
                let fragment = fragment?;
                let (rows, support) = lengths.entry(fragment.end - fragment.start).or_default();
                *rows = rows
                    .checked_add(1)
                    .ok_or_else(|| invalid("fragment row count overflow"))?;
                *support = support
                    .checked_add(fragment.support)
                    .ok_or_else(|| invalid("read support count overflow"))?;
            }
            output(&files.output, |writer| {
                writeln!(writer, "length\tfragment_rows\tread_support")?;
                for (length, (rows, support)) in lengths {
                    writeln!(writer, "{length}\t{rows}\t{support}")?;
                }
                Ok(())
            })?;
        }
        Command::Qc {
            qc_profile,
            contig_aliases,
            input: path,
            out,
            peaks,
            blacklist,
            tss,
            tss_cohort,
            sizes,
            mitochondrial_contigs,
            tss_center_radius,
            tss_flank_start,
            tss_flank_end,
        } => {
            let cache = Cache::open(path)?;
            let aliases = ReferenceContext::read(contig_aliases.as_deref())?;
            let peaks = peaks.map(|path| aliases.features(&path)).transpose()?;
            let blacklist = blacklist.map(|path| aliases.features(&path)).transpose()?;
            if let Some(features) = &peaks {
                check_regions(&cache, features, "peaks")?;
            }
            if let Some(features) = &blacklist {
                check_regions(&cache, features, "blacklist")?;
            }
            let mut options = QcOptions::new(cache.metadata().coordinate_state);
            options.deduplication = cache.deduplication();
            options.profile = qc_profile;
            options.tss_cohort = tss_cohort
                .as_deref()
                .map(qc::read_barcode_list)
                .transpose()?;
            if !mitochondrial_contigs.is_empty() {
                options.mitochondrial_contigs = mitochondrial_contigs;
            }
            let sizes = sizes
                .map(|path| matrix::read_genome_sizes(input(&path)?))
                .transpose()?;
            if let Some(sizes) = &sizes {
                checked_sizes(&cache, sizes)?;
                for features in peaks.iter().chain(&blacklist) {
                    validate_feature_bounds(features, sizes)?;
                }
            }
            mitochondrial(&cache, sizes.as_deref(), &options.mitochondrial_contigs)?;
            let tss = if let (Some(tss), Some(sizes)) = (tss, sizes) {
                let sites = aliases.tss(&tss)?;
                reference::check_overlap(&cache, sites.iter().map(|f| f.contig.as_str()), "TSS")?;
                Some(TssIndex::new_for_profile(
                    &sites,
                    &sizes,
                    TssOptions {
                        center_radius: tss_center_radius
                            .unwrap_or(qc_profile.windows().center_radius),
                        flank_start: tss_flank_start.unwrap_or(qc_profile.windows().flank_start),
                        flank_end: tss_flank_end.unwrap_or(qc_profile.windows().flank_end),
                    },
                    qc_profile,
                )?)
            } else {
                None
            };
            let report = qc::compute_cache(
                &cache,
                peaks.as_deref(),
                blacklist.as_deref(),
                &options,
                tss.as_ref(),
            )?;
            write_directory(&out, |directory| {
                write_qc(directory, &report, cache.metadata())
            })?;
        }
        Command::FilterCells {
            files,
            min_fragments,
        } => {
            let cache = Cache::open(files.input)?;
            let keep = cache
                .barcode_names()
                .iter()
                .enumerate()
                .filter_map(|(i, name)| {
                    (cache.by_cell_id(i).len() as u64 >= min_fragments).then_some(name.as_str())
                })
                .collect::<std::collections::HashSet<_>>();
            Cache::write_declared(
                files.output,
                cache.metadata(),
                cache
                    .fragments()
                    .filter(|f| keep.contains(f.barcode))
                    .map(|f| Ok(f.to_owned())),
                cache.identity(),
                resources.memory(64 * 1024 * 1024),
                true,
                cache.deduplication(),
            )?;
        }
        Command::SelectFeatures {
            files,
            min_count,
            min_cells,
        } => {
            let matrix = normalization::read_mex_limited(&files.input, limits)?;
            let mut sums = vec![(0u64, 0usize); matrix.features().len()];
            for (&row, &count) in matrix.view().indices().iter().zip(matrix.values()) {
                let row = row as usize;
                sums[row].0 = sums[row]
                    .0
                    .checked_add(count)
                    .ok_or_else(|| invalid("feature count overflow"))?;
                sums[row].1 += 1;
            }
            output(&files.output, |writer| {
                writeln!(writer, "feature_id\tcount\taccessible_cells")?;
                for (feature, (count, cells)) in matrix.features().iter().zip(sums) {
                    if count >= min_count && cells >= min_cells {
                        writeln!(writer, "{}\t{count}\t{cells}", feature.id)?;
                    }
                }
                Ok(())
            })?;
        }
        Command::Tfidf {
            input: path,
            out,
            method,
            scale,
            idf,
        } => {
            let matrix = normalization::read_mex_limited(&path, limits)?;
            let normalized = if let Some(idf) = idf {
                let parameters = TfidfParameters::read(input(&idf)?)?;
                normalization::tfidf_with_parameters(&matrix, &parameters)?
            } else {
                normalization::tfidf(&matrix, &TfidfOptions { method, scale })?
            };
            normalized.write_mex(&out)?;
        }
        Command::ImportMatrix(mut options) => {
            options.max_entries = limits.max_entries;
            options.max_axis_len = limits.max_axis_len;
            kira_atac::tenx::import(*options)?;
        }
        Command::ExportMatrix { input, out, format } => {
            let m = normalization::read_mex_limited(&input, limits)?;
            let gex = input.join("gex");
            write_directory(&out, |dir| {
                kira_atac::tenx::export_limited(
                    &m,
                    format,
                    dir,
                    gex.exists().then_some(gex.as_path()),
                    limits,
                )
            })?;
        }
        Command::Interchange(mut options) => {
            options.max_entries = limits.max_entries;
            options.max_axis = limits.max_axis_len;
            kira_atac::interchange::convert(*options)?;
        }
        Command::FitLsi {
            input,
            model,
            components,
            method,
            scale,
            seed,
            max_iterations,
            oversampling,
            tolerance,
            memory_limit,
        } => {
            if model.extension().is_some_and(|x| x == "gz") {
                return Err(invalid("use an uncompressed .kmp file"));
            }
            let counts = normalization::read_mex_limited(&input, limits)?;
            let model_data = kira_atac::projection::fit(
                &counts,
                &TfidfOptions { method, scale },
                &LsiOptions {
                    components,
                    seed,
                    max_iterations,
                    oversampling,
                    tolerance,
                    memory_limit,
                    allow_unconverged: false,
                },
            )?;
            output(&model, |writer| Ok(model_data.write(writer)?))?;
        }
        Command::Project {
            input,
            model,
            out,
            memory_limit,
        } => {
            let model = kira_matrix::ProjectionModel::read(
                io::BufReader::new(File::open(model)?),
                memory_limit as u64,
            )?;
            let matrix = normalization::read_mex_limited(&input, limits)?;
            write_directory(&out, |dir| {
                output(&dir.join("embeddings.tsv"), |writer| {
                    kira_atac::projection::project(&model, &matrix, memory_limit, writer)
                })
            })?;
        }
        Command::Lsi {
            counts,
            method,
            scale,
            allow_unconverged,
            input: path,
            out,
            components,
            seed,
            max_iterations,
            tolerance,
            oversampling,
            memory_limit,
        } => {
            let options = LsiOptions {
                components,
                seed,
                max_iterations,
                tolerance,
                oversampling,
                memory_limit,
                allow_unconverged,
            };
            let result = if counts {
                normalization::lsi_counts(
                    &normalization::read_mex_limited(&path, limits)?,
                    &TfidfOptions { method, scale },
                    &options,
                )?
            } else {
                normalization::lsi(
                    &normalization::read_normalized_mex_limited(&path, limits)?,
                    &options,
                )?
            };
            write_directory(&out, |directory| write_lsi(directory, &result))?;
        }
        Command::MotifEnrichment {
            completion_manifest,
            matching,
            background,
            selected,
            occurrences,
            out,
        } => {
            let background = input(&background)?
                .lines()
                .collect::<io::Result<Vec<_>>>()?;
            let selected = input(&selected)?.lines().collect::<io::Result<Vec<_>>>()?;
            let mut rows = input(&occurrences)?.lines();
            if rows.next().transpose()?.as_deref() != Some("peak_id\tmotif_id") {
                return Err(invalid(
                    "expected occurrence TSV header peak_id and motif_id",
                ));
            }
            let mut occurrences = Vec::new();
            for row in rows {
                let row = row?;
                let (peak, motif) = row
                    .split_once('\t')
                    .ok_or_else(|| invalid("expected two occurrence TSV columns"))?;
                occurrences.push(MotifOccurrence {
                    peak_id: peak.to_owned(),
                    motif_id: motif.to_owned(),
                });
            }
            if let Some(path) = &matching.balance_out
                && (path == &out || path.exists())
            {
                return Err(invalid("use a separate new balance output path"));
            }
            let analysis = motifs::analyze(&background, &selected, &occurrences, &matching)?;
            let mut batch = Batch::new(completion_manifest);
            let side = matching
                .balance_out
                .as_deref()
                .map(|p| batch.stage(p))
                .transpose()?;
            output(&batch.primary(&out)?, |writer| {
                writeln!(
                    writer,
                    "motif_id\tbackground_peaks\tselected_peaks\tbackground_with_motif\tselected_with_motif\tp_value\tq_value"
                )?;
                for result in &analysis.results {
                    writeln!(
                        writer,
                        "{}\t{}\t{}\t{}\t{}\t{}\t{}",
                        result.motif_id,
                        result.background_peaks,
                        result.selected_peaks,
                        result.background_with_motif,
                        result.selected_with_motif,
                        result.p_value,
                        result.q_value
                    )?;
                }
                Ok(())
            })?;
            if let Some(path) = side {
                output(&path, |w| analysis.write_balance(w))?;
            }
            batch.publish()?;
        }
        Command::MergeMatrices {
            allow_legacy,
            input: matrices,
            out,
        } => {
            let mut sources = Vec::new();
            let mut locations = std::collections::HashSet::new();
            for matrix in &matrices {
                let (sample, path) = matrix
                    .split_once('=')
                    .ok_or_else(|| invalid("each matrix input must be sample=path"))?;
                if !locations.insert(fs::canonicalize(path)?) {
                    return Err(invalid("repeated input library path"));
                }
                let matrix = normalization::read_mex_limited(Path::new(path), limits)?;
                require_counts(&matrix, false, allow_legacy)?;
                sources.push((sample, matrix));
            }
            let merged =
                multi_sample::merge(sources.iter().map(|(sample, matrix)| (*sample, matrix)))?;
            write_directory(&out, |directory| {
                merged.matrix.write_mex(&directory.join("counts"))?;
                output(&directory.join("cells.tsv"), |writer| {
                    merged.write_barcodes(writer)
                })
            })?;
        }
        Command::Pseudobulk {
            multiplexed,
            allow_legacy,
            input: path,
            metadata,
            group_by,
            out,
            min_cells,
        } => {
            let matrix = normalization::read_mex_limited(&path, limits)?;
            require_counts(&matrix, false, allow_legacy)?;
            let metadata = Metadata::read(input(&metadata)?, "barcode")?;
            let result = pseudobulk::aggregate_assigned(
                &matrix,
                &metadata,
                &group_by,
                min_cells,
                multiplexed,
            )?;
            write_directory(&out, |directory| {
                result.counts.write_mex(&directory.join("counts"))?;
                output(&directory.join("members.tsv"), |writer| {
                    result.write_members(&matrix, writer)
                })?;
                output(&directory.join("groups.tsv"), |writer| {
                    result.write_groups(writer)
                })
            })?;
        }
        Command::Differential {
            completion_manifest,
            allow_legacy,
            mut design,
            input: path,
            metadata,
            contrast,
            out,
            min_replicates,
            permutations,
            seed,
        } => {
            if design.design_out.as_ref() == Some(&out) || design.counts_out.as_ref() == Some(&out)
            {
                return Err(invalid("design and result paths must differ"));
            }
            let matrix = normalization::read_mex_limited(&path.join("counts"), limits)?;
            require_counts(&matrix, true, allow_legacy)?;
            if design.method == differential::DifferentialMethod::NegativeBinomial
                && matrix.provenance().is_some_and(|p| {
                    p.weight_by_support
                        || matches!(
                            p.counting,
                            CountingStrategy::Coverage | CountingStrategy::Binary
                        )
                })
            {
                return Err(invalid(
                    "negative binomial analysis requires unweighted fragment or insertion counts",
                ));
            }
            let table = fs::read(path.join("groups.tsv"))?;
            match matrix.provenance().and_then(|p| p.groups_sha256.as_deref()) {
                Some(digest) if digest != pseudobulk::groups_digest(&table) => {
                    return Err(invalid("groups.tsv disagrees with pseudobulk counts"));
                }
                None if !allow_legacy => {
                    return Err(invalid("unbound groups.tsv requires --allow-legacy"));
                }
                _ => {}
            }
            let groups = Metadata::read(table.as_slice(), "group_id")?;
            let samples = Metadata::read(input(&metadata)?, "sample_id")?;
            let mut batch = Batch::new(completion_manifest);
            design.counts_out = design
                .counts_out
                .as_deref()
                .map(|p| batch.stage(p))
                .transpose()?;
            design.design_out = design
                .design_out
                .as_deref()
                .map(|p| batch.stage(p))
                .transpose()?;
            output(&batch.primary(&out)?, |writer| {
                differential::analyze(
                    &matrix,
                    &groups,
                    &samples,
                    &contrast,
                    &DifferentialOptions {
                        min_replicates,
                        permutations,
                        seed,
                    },
                    &design,
                    writer,
                )
            })?;
            batch.publish()?;
        }
        Command::Matrix {
            fragment_coordinates,
            blocks,
            deduplication,
            contig_aliases,
            input: path,
            out,
            matrix_type,
            features,
            sizes,
            bin_size,
            counting,
            weight_by_support,
            format,
        } => {
            if let Some(coordinates) = fragment_coordinates {
                if !matches!(matrix_type, MatrixType::Peaks | MatrixType::Custom)
                    || !matches!(format, MatrixFormat::Mex | MatrixFormat::MatrixMarket)
                {
                    return Err(invalid(
                        "direct fragment counting supports peaks or custom intervals and KIRA MEX or Matrix Market output",
                    ));
                }
                let sizes = matrix::read_genome_sizes(input(
                    &sizes.ok_or_else(|| invalid("missing sizes"))?,
                )?)?;
                let regions = ReferenceContext::read(contig_aliases.as_deref())?
                    .features(&features.ok_or_else(|| invalid("missing features"))?)?;
                validate_feature_bounds(&regions, &sizes)?;
                let counts = matrix::from_stream(
                    records(&path)?,
                    regions,
                    &sizes,
                    &MatrixOptions {
                        counting,
                        weight_by_support,
                        coordinates,
                    },
                    limits,
                )?;
                return if matches!(format, MatrixFormat::Mex) {
                    counts.write_mex(&out)
                } else {
                    output(&out, |w| counts.write_matrix_market(w))
                };
            }
            let cache = Cache::open(path)?;
            let options = MatrixOptions {
                counting,
                weight_by_support,
                coordinates: cache.metadata().coordinate_state,
            };
            let sizes = sizes
                .map(|path| matrix::read_genome_sizes(input(&path)?))
                .transpose()?;
            if let Some(sizes) = &sizes {
                checked_sizes(&cache, sizes)?;
            }
            let matrix = match (matrix_type, features, sizes.as_deref(), bin_size) {
                (MatrixType::Peaks | MatrixType::Custom, Some(features), sizes, None) => {
                    let features =
                        ReferenceContext::read(contig_aliases.as_deref())?.features(&features)?;
                    if let Some(sizes) = sizes {
                        validate_feature_bounds(&features, sizes)?;
                    }
                    check_regions(&cache, &features, "matrix features")?;
                    if matches!(format, MatrixFormat::Mex | MatrixFormat::MatrixMarket) {
                        let spool = matrix::spool_features(
                            &cache,
                            &features,
                            &options,
                            None,
                            resources.spool(blocks),
                            sizes,
                            deduplication,
                        )?;
                        return if matches!(format, MatrixFormat::Mex) {
                            spool.write_mex(&out)
                        } else {
                            output(&out, |w| spool.write_matrix_market(w))
                        };
                    }
                    matrix::from_cache(&cache, &features, &options, None, blocks)?
                }
                (MatrixType::Tiles, None, Some(sizes), Some(width)) => {
                    let tiles = matrix::spool_tiles(
                        &cache,
                        sizes,
                        width,
                        &options,
                        resources.spool(blocks),
                        deduplication,
                    )?;
                    return match format {
                        MatrixFormat::Mex => tiles.write_mex(&out),
                        MatrixFormat::Atac | MatrixFormat::Arc => {
                            Err(invalid("10x peak export requires peak features"))
                        }
                        MatrixFormat::MatrixMarket => {
                            output(&out, |w| tiles.write_matrix_market(w))
                        }
                    };
                }
                _ => {
                    return Err(invalid(
                        "peaks and custom matrices require --features, tiles require --sizes and --bin-size",
                    ));
                }
            };
            let matrix = matrix.with_source(&cache, sizes.as_deref(), deduplication)?;
            match format {
                MatrixFormat::Mex => matrix.write_mex(&out)?,
                MatrixFormat::Atac | MatrixFormat::Arc => write_directory(&out, |dir| {
                    kira_atac::tenx::export_limited(
                        &matrix,
                        if matches!(format, MatrixFormat::Atac) {
                            kira_atac::tenx::Profile::Atac
                        } else {
                            kira_atac::tenx::Profile::Arc
                        },
                        dir,
                        None,
                        limits,
                    )
                })?,
                MatrixFormat::MatrixMarket => {
                    output(&out, |writer| matrix.write_matrix_market(writer))?
                }
            }
        }
    }
    kira_atac::resources::check_rss()?;
    Ok(())
}

fn parse_cli() -> Result<Cli> {
    let parsed = if cfg!(debug_assertions) {
        // Building the derived clap command tree uses more than the default
        // Windows main-thread stack in unoptimized builds.
        std::thread::Builder::new()
            .name("cli-parser".into())
            .stack_size(4 * 1024 * 1024)
            .spawn(Cli::try_parse)?
            .join()
            .unwrap_or_else(|panic| std::panic::resume_unwind(panic))
    } else {
        Cli::try_parse()
    };
    Ok(parsed.unwrap_or_else(|error| error.exit()))
}

fn main() -> ExitCode {
    match parse_cli().and_then(|cli| {
        Hardware::detect()?;
        run(cli.command, cli.limits)
    }) {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("kira-atac: {error}");
            ExitCode::FAILURE
        }
    }
}
