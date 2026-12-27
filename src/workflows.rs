use super::*;
pub(super) fn write_features(path: &Path, features: &[matrix::Feature]) -> Result<()> {
    output(path, |writer| {
        for feature in features {
            writeln!(
                writer,
                "{}\t{}\t{}\t{}",
                feature.contig, feature.start, feature.end, feature.id
            )?;
        }
        Ok(())
    })
}

pub(super) fn write_qc(
    directory: &Path,
    report: &qc::QcReport,
    metadata: &CacheMetadata,
) -> Result<()> {
    output(&directory.join("cells.tsv"), |writer| {
        report.write_cells(writer)
    })?;
    output(&directory.join("fragment_lengths.tsv"), |writer| {
        report.write_lengths(writer)
    })?;
    if report.tss_profile.is_some() {
        output(&directory.join("tss_profile.tsv"), |writer| {
            report.write_tss_profile(writer)
        })?;
    }
    let cells = report.cells.len();
    let fragments = report
        .cells
        .iter()
        .map(|cell| u128::from(cell.fragments))
        .sum::<u128>();
    let support = report
        .cells
        .iter()
        .map(|cell| u128::from(cell.supporting_pairs))
        .sum::<u128>();
    output(&directory.join("libraries.tsv"), |writer| {
        writeln!(
            writer,
            "sample_id\tlibrary_id\tobserved_barcodes\tfragment_rows\tsupporting_pairs"
        )?;
        writeln!(
            writer,
            "{}\t{}\t{cells}\t{fragments}\t{support}",
            metadata.sample, metadata.library
        )?;
        Ok(())
    })?;
    output(&directory.join("summary.json"), |writer| {
        writeln!(
            writer,
            "{{\"observed_barcodes\":{cells},\"fragment_rows\":{fragments},\"supporting_pairs\":{support},\"coordinate_state\":\"{}\",\"qc_profile\":{},\"tss_cohort_size\":{},\"tss_windows\":{}}}",
            metadata.coordinate_state,
            serde_json::json!(report.profile),
            report.tss_cohort_size,
            serde_json::json!(report.tss_windows)
        )?;
        Ok(())
    })?;
    output(&directory.join("report.html"), |writer| {
        writeln!(
            writer,
            "<!doctype html><html lang=\"en\"><meta charset=\"utf-8\"><title>ATAC quality control</title><h1>ATAC quality control</h1><dl><dt>Observed barcodes</dt><dd>{cells}</dd><dt>Fragment rows</dt><dd>{fragments}</dd><dt>Supporting pairs</dt><dd>{support}</dd></dl><a href=\"cells.tsv\">Per-cell metrics</a></html>"
        )?;
        Ok(())
    })
}

pub(super) fn write_lsi(directory: &Path, result: &normalization::LsiResult) -> Result<()> {
    output(&directory.join("embeddings.tsv"), |writer| {
        result.write_embeddings(writer)
    })?;
    output(&directory.join("loadings.tsv"), |writer| {
        result.write_loadings(writer)
    })?;
    output(&directory.join("singular_values.tsv"), |writer| {
        result.write_singular_values(writer)
    })?;
    if !result.converged {
        eprintln!("warning: LSI tolerance not met, publishing approximate factors by request");
    }
    if !result.depth_correlations.is_empty() {
        output(&directory.join("depth_correlations.tsv"), |writer| {
            writeln!(writer, "component\tpearson_count_depth")?;
            for (i, r) in result.depth_correlations.iter().enumerate() {
                writeln!(
                    writer,
                    "{}\t{}",
                    i + 1,
                    r.map_or_else(|| "NA".into(), |v| v.to_string())
                )?;
            }
            Ok(())
        })?;
    }
    output(&directory.join("diagnostics.tsv"), |writer| {
        result.write_diagnostics(writer)
    })?;
    result.write_manifest(directory)
}

pub(super) fn run_workflow(mut options: RunFiles, resources: limits::ResourceLimits) -> Result<()> {
    if options
        .min_tss_enrichment
        .is_some_and(|value| !value.is_finite() || value < 0.0)
    {
        return Err(invalid(
            "minimum TSS enrichment must be finite and nonnegative",
        ));
    }
    options.cell_filters.application_library = Some(options.library.clone());
    let metadata = CacheMetadata {
        sample: options.sample,
        library: options.library,
        reference: options.reference,
        coordinate_state: options.coordinates,
    };
    let sizes = matrix::read_genome_sizes(input(&options.sizes)?)?;
    let identity = identify(&sizes, options.reference_fasta.as_deref())?;
    let aliases = ReferenceContext::read(options.contig_aliases.as_deref())?;
    let peaks = aliases.features(&options.peaks)?;
    let blacklist = options
        .blacklist
        .map(|path| aliases.features(&path))
        .transpose()?;
    validate_feature_bounds(&peaks, &sizes)?;
    if let Some(features) = &blacklist {
        validate_feature_bounds(features, &sizes)?;
    }
    let sites = options.tss.map(|path| aliases.tss(&path)).transpose()?;

    write_directory(&options.out, |root| {
        let cache_path = root.join("fragments.katac");
        {
            options.stream.import(
                &cache_path,
                &options.fragments,
                &metadata,
                Some(&sizes),
                Some(&identity),
                options.deduplication,
            )?;
        }
        let cache = Cache::open(&cache_path)?;
        check_regions(&cache, &peaks, "peaks")?;
        if let Some(features) = &blacklist {
            check_regions(&cache, features, "blacklist")?;
        }
        let tss = sites
            .as_ref()
            .map(|sites| {
                reference::check_overlap(&cache, sites.iter().map(|f| f.contig.as_str()), "TSS")?;
                TssIndex::new_for_profile(
                    sites,
                    &sizes,
                    options.qc_profile.windows(),
                    options.qc_profile,
                )
            })
            .transpose()?;
        let mut qc_options = QcOptions::new(options.coordinates);
        qc_options.deduplication = cache.deduplication();
        qc_options.profile = options.qc_profile;
        qc_options.tss_cohort = options
            .tss_cohort
            .as_deref()
            .map(qc::read_barcode_list)
            .transpose()?;
        if !options.cell_filters.mitochondrial_contigs.is_empty() {
            mitochondrial(
                &cache,
                Some(&sizes),
                &options.cell_filters.mitochondrial_contigs,
            )?;
            qc_options.mitochondrial_contigs = options.cell_filters.mitochondrial_contigs.clone();
        }
        let report = qc::compute_cache(
            &cache,
            Some(&peaks),
            blacklist.as_deref(),
            &qc_options,
            tss.as_ref(),
        )?;
        let qc_dir = root.join("qc");
        fs::create_dir(&qc_dir)?;
        write_qc(&qc_dir, &report, &metadata)?;

        let retained = qc::select(
            &report,
            &options.cell_filters,
            options.min_fragments,
            options.min_tss_enrichment,
            &qc_dir,
        )?;
        if !options.tfidf && options.lsi_components.is_none() {
            return matrix::spool_features(
                &cache,
                &peaks,
                &MatrixOptions {
                    counting: options.counting,
                    coordinates: options.coordinates,
                    weight_by_support: false,
                },
                Some(&retained),
                resources.spool(options.blocks),
                Some(&sizes),
                options.deduplication,
            )?
            .write_mex(&root.join("matrix"));
        }
        let counts = matrix::from_cache(
            &cache,
            &peaks,
            &MatrixOptions {
                counting: options.counting,
                coordinates: options.coordinates,
                weight_by_support: false,
            },
            Some(&retained),
            options.blocks,
        )?;
        let counts = counts.with_source(&cache, Some(&sizes), options.deduplication)?;
        counts.write_mex(&root.join("matrix"))?;
        if options.tfidf {
            let normalized = normalization::tfidf(&counts, &TfidfOptions::default())?;
            normalized.write_mex(&root.join("normalized"))?;
        }
        if let Some(components) = options.lsi_components {
            let result = normalization::lsi_counts(
                &counts,
                &TfidfOptions::default(),
                &LsiOptions {
                    components,
                    memory_limit: resources.memory(LsiOptions::default().memory_limit),
                    ..Default::default()
                },
            )?;
            let lsi_dir = root.join("lsi");
            fs::create_dir(&lsi_dir)?;
            write_lsi(&lsi_dir, &result)?;
        }
        Ok(())
    })
}
