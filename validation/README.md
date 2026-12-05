# Run the Map-Kinase validation suite

From PowerShell at the repository root, run:

```powershell
.\validation_artifacts\test_dependencies\python\Scripts\python.exe -B validation/run_tests.py
```

When the report is ready, the runner prints `Current-version PDF:` and its path. Each run gets a fresh folder under `validation_artifacts/current-*/`. Open `MapKinase_Validation_Report.pdf` for the illustrated results or `summary.json` for the core verdicts and additional checks. The PDF can also be generated for a failing run. After the command returns, `$LASTEXITCODE` gives the overall result: **0** passed, **1** an assertion failed, **2** an execution error or blocked coverage. Report-generation errors are recorded in `workflow.json`.

<details>
<summary>First-time setup if the validation Python environment is missing</summary>

Install Chrome and run these commands from the repository root. They prepare the Python environment and the local browser assets used by the suite.

```powershell
py -3.12 -m venv .\validation_artifacts\test_dependencies\python
$validationPython = ".\validation_artifacts\test_dependencies\python\Scripts\python.exe"
& $validationPython -m pip install -r requirements.txt -r validation/requirements.txt
& $validationPython -B validation/prepare_browser_assets.py
```

</details>

## What the suite does

The runner exercises the current working tree with controlled inputs. The core cases compare production pathway data, rendered shapes, labels, menus and exports with hand-authored expectations. Additional checks cover input handling, protein and PTM selection, enrichment calculations and jobs, browser interactions, and the validation runner itself. The report includes screenshots and evidence from the run. For an individual failure, use its test ID to find the assertion, expected and observed values, and evidence folder or log.

The real-data parity and performance benchmark is separate from the standard suite. To run its Awasthi parity comparison, use the validation Python environment:

```powershell
& .\validation_artifacts\test_dependencies\python\Scripts\python.exe -B -m validation.benchmark_pathway_enrichment --awasthi
```

The benchmark reads its processed input and frozen reference files from [`pathway_enrichment_benchmark/awasthi`](pathway_enrichment_benchmark/awasthi/README.md); it no longer depends on the ignored `experiments/gcr_ssgsea3` directory. The regular enrichment regression tests use their own small frozen fixtures.

## Core cases

In the IDs below, `<backend>` stands for **CST**, **KEGG**, or **WikiPathways**. Each expansion is a separate case. PTM means post-translational modification.

| Report ID | What it checks |
| --- | --- |
| `ALN-001.<backend>.AB-AB`, `.AB-BA`, `.BA-AB`, `.BA-BA` | The first pair gives the protein column order, the second the PTM column order. Across all four permutations, each measurement, fill and outline must follow its named comparison in the rendered segments. |
| `ALN-001.<backend>.named-legend` | The visible legend and exported project preserve comparison names. |
| `ID-001.<backend>.control` | When the same family member wins both comparisons, its accession, label and measurements agree across segments. |
| `ID-001.<backend>.member-switch` | When different family members win individual comparisons, the combined view selects one representative and uses its values consistently. |
| `SITE-001.<backend>.priority` | The four displayed sites follow regulatory priority and measurement magnitude. |
| `SITE-002.<backend>.control-all` | A cap of ten exposes the complete fixture inventory in the expected order. |
| `SITE-002.<backend>.limited` | A cap of four limits visible sites while preserving the menu inventory. |
| `SITE-002.<backend>.reversed` | Reversing the input rows preserves the same four displayed sites and their rank. |
| `PTM-002.<backend>.explicit-double` | An explicit `125;127` observation has one body and two ordered site-annotation cards. Separate observations at 125 and 127 remain distinct. |
| `PTM-002.<backend>.single-site-annotation` | A composite observation with an annotation only at 127 shows only that site's card. |
| `PTM-002.<backend>.separate-rows` | Separate rows for 125 and 127 produce two single-site placements. |
| `ALN-001.CST.metabolite` | A synthetic metabolite remains searchable and its values follow protein comparison names when metabolite columns are reversed. |
| `ALN-001.CST.metabolite-segments` | A user can add and move a metabolite, retaining its comparison values and rendered segments. |
| `HARNESS-001.protected-files` | Checksums detect changes to protected inputs and resources. |
| `HARNESS-002.assertion-sensitivity` | Deliberately corrupts copies of observations to verify that the checks catch a swapped PTM value, a wrong member outline and a lost site. |

## Additional browser tests

| Report ID | What it checks |
| --- | --- |
| `ID-002.<backend>.manual` | Select a different protein family member in the viewer and verify the resulting identity and values. |
| `SITE-003.<backend>.recovery` | Recover a hidden PTM site from the menu and inspect the updated viewer. |
| `APPEARANCE-UI-001.preview-before-apply` | Preview edits to node size and label spacing, then verify that Apply commits them to the viewer. |
| `IN-UI-001.species-exclusion-warning` | Upload one matching and one unmatched accession for mouse. The run completes and suppresses the warning at exactly 50% unmatched. |
| `KS-001.synthetic-viewer-composition` | Select a PTM, render its kinase and substrate, and check the relationship, comparison segments and keyboard movement. |
| `WEB-UI-001.{kegg,wikipathways,cst}-background-tab-persistence` | All three check pending comparison choices, Run, representative selection and failed-run preservation. KEGG and WikiPathways also switch tabs repeatedly and verify the background image and moved protein/PTM positions on return. |
| `MULTIPTM-004.<backend>.mixed` | Render observations from two datasets with their own identities and shapes, then exercise menu actions and movement. |
| `MULTIPTM-004.<backend>.large-single` | Check enlarged PTMs in single-comparison mode, including their labels, outlines and component ownership. |
| `MULTIPTM-004.<backend>.three-comparisons` | Check the segments and outlines of PTMs displaying three comparisons. |
| `MULTIPTM-004.<backend>.adjacent` | Add a neighboring protein and verify the expected PTM inventory and geometry. |
| `MULTIPTM-004.<backend>.crowded` | Place an obstruction over the pathway. KEGG and WikiPathways retain assigned slots. CST reports unavailable space and preserves the user's choices after failed recovery. |
| `MULTIPTM-006.input-upload-to-pathway` | Upload and map three PTM files, check their observations in a pathway, restore settings, remove one file and reject invalid input. |
| `MULTIPTM-007.custom-layout-figure-roundtrip` | Move PTMs, export web and CST layouts, and import them into Figure Creation. Check body and label placement, replacement observations and menu recovery. |

The `MULTIPTM-004` IDs use lowercase backend names (`cst`, `kegg`, `wikipathways`).

## Additional unit and integration tests

Expand a group to find an individual test. The group name matches its `.txt` log in the run folder. Each linked name opens the source file containing the assertions.

<details>
<summary>isoform-selection (4 tests)</summary>

| Test | What it checks |
| --- | --- |
| [`test_explicit_scope`](check_isoform_selection.py#L36) | Determine the selection scope from the active comparison or displayed subset. |
| [`test_final_payload_all_backends`](check_isoform_selection.py#L42) | Verify the final accession and signed values in each backend payload. |
| [`test_nonfinite_zero_ties_and_missing`](check_isoform_selection.py#L26) | Exercise selection with infinities, zero, tied scores and missing measurements. |
| [`test_scopes_and_same_accession_segments`](check_isoform_selection.py#L17) | Keep all displayed segments on the accession chosen for that scope. |

</details>

<details>
<summary>approved-rules (26 tests)</summary>

| Test | What it checks |
| --- | --- |
| [`test_cst_all_ranked_sites_retained`](check_repair_rules.py#L130) | Retain every ranked site in the CST inventory. |
| [`test_cst_configured_subset_determines_representative`](check_repair_rules.py#L159) | Choose the CST representative using the configured comparisons. |
| [`test_cst_explicit_double_site_row_is_one_shape_and_separate_rows_stay_separate`](check_repair_rules.py#L147) | Render one composite for an explicit double site and independent entries for separate rows. |
| [`test_cst_explicit_member_selection_survives_save_reload`](check_repair_rules.py#L165) | Reload a saved, explicitly selected family member. |
| [`test_cst_fixed_representative`](check_repair_rules.py#L52) | Use one representative across CST comparison segments. |
| [`test_cst_manual_metabolite_survives_save_and_rebinds_current_values`](check_repair_rules.py#L181) | Reload a manually added metabolite with the current dataset's values. |
| [`test_cst_missing_current_comparison_keeps_representative`](check_repair_rules.py#L117) | Preserve the representative when its active measurement is missing. |
| [`test_cst_missing_first_value_keeps_identity_in_saved_node`](check_repair_rules.py#L207) | Keep the saved accession when its first measurement is missing. |
| [`test_cst_no_ptm_value_substitution`](check_repair_rules.py#L110) | Preserve a missing PTM value without borrowing another measurement. |
| [`test_cst_optional_ptm_identity_metadata_is_preserved`](check_repair_rules.py#L134) | Carry optional PTM identity fields through CST processing. |
| [`test_cst_regulatory_ptm_does_not_choose_protein`](check_repair_rules.py#L123) | Select the protein independently of regulatory PTM priority. |
| [`test_cst_site_tie_is_numeric_position_not_row_order`](check_repair_rules.py#L214) | Break site ties by numeric position across row permutations. |
| [`test_cst_tie_is_accession_order_independent`](check_repair_rules.py#L104) | Resolve tied accessions consistently across input orders. |
| [`test_ks_context_aligns_named_values_and_ranks_sites`](check_repair_rules.py#L314) | Align kinase–substrate values by comparison name and rank sites. |
| [`test_ks_hidden_site_retains_numeric_measurements`](check_repair_rules.py#L327) | Keep numeric measurements for hidden kinase–substrate sites. |
| [`test_psp_annotation_on_only_one_composite_site_names_that_site`](check_repair_rules.py#L94) | Identify the annotated member of a partially annotated composite. |
| [`test_psp_annotations_are_associated_with_each_explicit_composite_site`](check_repair_rules.py#L79) | Associate each annotation with its own composite-site position. |
| [`test_psp_duplicate_records_are_preserved`](check_repair_rules.py#L59) | Retain duplicate PhosphoSitePlus records. |
| [`test_web_compound_payload_preserves_named_values`](check_repair_rules.py#L272) | Preserve named measurements in the web compound payload. |
| [`test_web_explicit_double_site_is_one_ptm_entry_with_site_annotations`](check_repair_rules.py#L241) | Represent an explicit double site as one web entry with site-specific annotations. |
| [`test_web_family_payload_has_one_selected_member_and_alternatives`](check_repair_rules.py#L286) | Expose the selected family member and its alternatives in the web payload. |
| [`test_web_metabolite_columns_align_by_name`](check_repair_rules.py#L267) | Align metabolite columns by comparison name. |
| [`test_web_missing_values_do_not_fall_back_to_first_member`](check_repair_rules.py#L296) | Preserve missing values for the selected web family member. |
| [`test_web_no_usable_protein_is_not_selected`](check_repair_rules.py#L225) | Leave selection empty when no web protein has usable data. |
| [`test_web_ptm_alignment_and_rank`](check_repair_rules.py#L229) | Align web PTM comparisons and verify their rank. |
| [`test_web_representative_and_accession_ties`](check_repair_rules.py#L220) | Check web representative choice and accession tie-breaking. |

</details>

<details>
<summary>input-validation (15 tests)</summary>

| Test | What it checks |
| --- | --- |
| [`test_cst_zero_is_measured_and_white`](check_input_rules.py#L28) | Treat zero as a measured value with white fill. |
| [`test_empty_species_input_has_no_warning`](check_input_rules.py#L145) | Suppress the species warning for empty input. |
| [`test_example_settings_reference_bundled_columns`](check_input_rules.py#L237) | Verify bundled example settings refer to columns in the supplied files. |
| [`test_finite_values_beyond_gradient_limits_saturate_to_endpoint_colors`](check_input_rules.py#L67) | Clamp out-of-range finite measurements to the gradient endpoints. |
| [`test_infinite_tokens_rejected_but_large_finite_values_are_valid`](check_input_rules.py#L47) | Reject infinity tokens and accept large finite measurements. |
| [`test_input_rows_are_never_combined_into_composite_sites`](check_input_rules.py#L198) | Keep separate input rows as separate sites. |
| [`test_protein_current_missing_value_matrix`](check_input_rules.py#L205) | Check missing-value handling in protein comparison and outline columns. |
| [`test_protein_duplicate_accession_is_rejected_with_rows`](check_input_rules.py#L96) | Report duplicate protein accessions with their row locations. |
| [`test_ptm_current_missing_value_matrix`](check_input_rules.py#L221) | Check missing-value handling in PTM comparison and outline columns. |
| [`test_ptm_one_positive_integer_site_per_row`](check_input_rules.py#L174) | Accept positive site positions and explicit semicolon-delimited sets, and reject malformed positions. |
| [`test_species_filter_control_keeps_matching_species`](check_input_rules.py#L166) | Keep accessions matching the selected species. |
| [`test_species_filter_excludes_foreign_rows_and_reports_fraction`](check_input_rules.py#L111) | Exclude foreign rows and report their fraction. |
| [`test_species_membership_uses_only_selected_local_table`](check_input_rules.py#L150) | Determine membership from the selected species reference table. |
| [`test_species_warning_counts_distinct_ids_not_repeated_ptm_sites`](check_input_rules.py#L135) | Count distinct accessions when a protein has repeated PTM sites. |
| [`test_species_warning_requires_strictly_more_than_half_of_unique_ids`](check_input_rules.py#L123) | Warn only above 50% unmatched unique accessions. |

</details>

<details>
<summary>ptm-modification (3 tests)</summary>

| Test | What it checks |
| --- | --- |
| [`test_non_phosphorylation_does_not_read_kinase_data`](check_ptm_modifications.py#L64) | Skip kinase data for non-phosphorylation input. |
| [`test_other_has_no_psp_or_kinase_annotations`](check_ptm_modifications.py#L41) | Give the generic “other” modification no PSP or kinase annotations. |
| [`test_same_lysine_annotations_match_only_selected_modification_and_species`](check_ptm_modifications.py#L15) | Match lysine annotations by both modification and species. |

</details>

<details>
<summary>multi-ptm-datasets (17 tests)</summary>

| Test | What it checks |
| --- | --- |
| [`test_canonical_and_engine_table_formats_agree`](check_multi_ptm_datasets.py#L214) | Compare canonical and engine table representations. |
| [`test_combined_order_and_single_cap_follow_hand_authored_ledger`](check_multi_ptm_datasets.py#L49) | Check pooled site order and the shared cap against hand-authored expectations. |
| [`test_composite_is_one_observation_and_separate_sites_stay_separate`](check_multi_ptm_datasets.py#L157) | Keep explicit composites and separate sites distinct. |
| [`test_dataset_and_source_row_permutations_preserve_rank_and_ids`](check_multi_ptm_datasets.py#L96) | Preserve identities and rank across dataset and row permutations. |
| [`test_exact_scientific_ties_do_not_depend_on_dataset_order_or_name`](check_multi_ptm_datasets.py#L145) | Resolve scientific ties independently of dataset order and names. |
| [`test_identical_upload_instances_require_distinct_ids_and_keep_both`](check_multi_ptm_datasets.py#L176) | Retain identical uploads as separate instances with distinct IDs. |
| [`test_input_and_nested_annotations_are_not_mutated_or_shared`](check_multi_ptm_datasets.py#L186) | Keep input tables and nested annotations independent of output mutations. |
| [`test_malformed_schema_provenance_measurements_and_caps_fail_clearly`](check_multi_ptm_datasets.py#L221) | Reject malformed schemas, provenance, measurements and caps. |
| [`test_missing_and_composite_observations_export_as_strict_json`](check_multi_ptm_datasets.py#L207) | Serialize missing and composite observations as strict JSON. |
| [`test_neither_modification_has_reserved_places`](check_multi_ptm_datasets.py#L123) | Allow either modification to fill the available slots. |
| [`test_numeric_ties_and_missing_values_have_independent_expected_order`](check_multi_ptm_datasets.py#L114) | Check expected ordering for numeric ties and missing values. |
| [`test_outline_suffix_alignment_preserves_existing_case_and_spacing_policy`](check_multi_ptm_datasets.py#L75) | Preserve case and spacing rules when matching outline columns. |
| [`test_prepared_identity_survives_filter_annotation_and_json_round_trip`](check_multi_ptm_datasets.py#L163) | Carry prepared IDs through filtering, annotation and JSON serialization. |
| [`test_renaming_shape_swaps_and_comparison_order_do_not_reselect`](check_multi_ptm_datasets.py#L106) | Keep selection stable after renaming, swapping shapes or reordering comparisons. |
| [`test_same_modification_and_exact_duplicate_rows_are_retained`](check_multi_ptm_datasets.py#L136) | Retain duplicate rows from the same modification. |
| [`test_same_site_annotations_remain_attached_to_their_dataset`](check_multi_ptm_datasets.py#L85) | Keep same-site annotations attached to their source dataset. |
| [`test_same_site_keeps_values_outlines_type_tooltip_and_shape_separate`](check_multi_ptm_datasets.py#L61) | Keep each same-site record's values, outlines, tooltip, type and shape together. |

</details>

<details>
<summary>multi-ptm-backends (18 tests)</summary>

| Test | What it checks |
| --- | --- |
| [`test_all_backends_keep_same_site_observations_and_combined_order`](check_multi_ptm_backends.py#L123) | Compare same-site observations and pooled ranking across all three backends. |
| [`test_caller_tables_and_configs_are_unchanged`](check_multi_ptm_backends.py#L333) | Verify processing preserves caller tables and configurations. |
| [`test_cst_ortholog_matching_preserves_source_identity_and_fallback`](check_multi_ptm_backends.py#L380) | Check source identity and fallback during CST ortholog matching. |
| [`test_dataset_row_order_names_and_shapes_do_not_change_backend_selection`](check_multi_ptm_backends.py#L307) | Keep backend selection stable across row and dataset permutations, renaming and shape changes. |
| [`test_duplicate_dataset_ids_fail_before_payload_generation`](check_multi_ptm_backends.py#L361) | Reject duplicate dataset IDs before building the payload. |
| [`test_duplicate_rows_same_modification_and_full_inventory_are_preserved`](check_multi_ptm_backends.py#L322) | Retain duplicate rows and the full observation inventory. |
| [`test_empty_collection_and_conflicting_legacy_arguments`](check_multi_ptm_backends.py#L389) | Check empty collections and conflicting legacy inputs. |
| [`test_legacy_single_dataset_keys_and_shape_setting_remain_readable`](check_multi_ptm_backends.py#L368) | Read older single-dataset keys and shape settings. |
| [`test_measurements_shapes_annotations_and_outlines_stay_with_each_dataset`](check_multi_ptm_backends.py#L261) | Keep measurements, styling and annotations with the originating dataset. |
| [`test_mutating_payload_annotations_does_not_change_source_or_other_inventory`](check_multi_ptm_backends.py#L344) | Isolate source and sibling annotations from payload edits. |
| [`test_nearby_metabolite_blocks_the_slots_it_overlaps`](check_multi_ptm_backends.py#L96) | Block slots overlapped by a nearby metabolite. |
| [`test_one_total_cap_retains_complete_catalog_and_cst_menu_inventory`](check_multi_ptm_backends.py#L291) | Apply one display cap and retain the complete catalog and CST menu. |
| [`test_ptm_only_representative_uses_highest_ranked_site_across_proteins`](check_multi_ptm_backends.py#L202) | Choose a PTM-only representative from the highest-ranked site across proteins. |
| [`test_ptm_only_viewers_share_accessions_and_choose_display_labels`](check_multi_ptm_backends.py#L141) | Compare PTM-only accessions and display labels across viewers. |
| [`test_regulatory_symbols_accept_opaque_dataset_ids`](check_multi_ptm_backends.py#L281) | Resolve regulatory symbols when dataset IDs are opaque. |
| [`test_third_dataset_reaches_web_and_cst_with_its_own_square_shape`](check_multi_ptm_backends.py#L240) | Carry the third dataset and its square shape into web and CST viewers. |
| [`test_touching_protein_boxes_block_the_shared_edge_slots`](check_multi_ptm_backends.py#L101) | Block shared-edge slots between touching protein boxes. |
| [`test_unmatched_protein_boxes_are_white_only_in_ptm_only_mode`](check_multi_ptm_backends.py#L176) | Check unmatched protein box colors in PTM-only and other modes. |

</details>

<details>
<summary>ranking-rules (2 tests)</summary>

| Test | What it checks |
| --- | --- |
| [`test_missing_hmdb_reference_emits_warning`](check_ranking_rules.py#L22) | Warn when the HMDB reference is unavailable. |
| [`test_ptm_sites_remain_independent_observations`](check_ranking_rules.py#L17) | Count PTM rows independently, including after filtering. |

</details>

<details>
<summary>appearance-editor (4 tests)</summary>

| Test | What it checks |
| --- | --- |
| [`test_appearance_values_are_bounded_and_validated`](check_appearance_editor.py#L19) | Bound and validate appearance values. |
| [`test_custom_pathway_export_and_import_preserve_appearance`](check_appearance_editor.py#L39) | Round-trip appearance through custom pathway export and import. |
| [`test_editor_markup_contains_preview_tabs_and_explicit_apply`](check_appearance_editor.py#L81) | Check the editor's preview tabs and Apply control. |
| [`test_unapplied_drafts_are_separate_from_viewer_apply`](check_appearance_editor.py#L62) | Keep draft settings separate from the applied viewer state. |

</details>

<details>
<summary>runner-harness (13 tests)</summary>

| Test | What it checks |
| --- | --- |
| [`test_absent_backend_is_blocked_not_fabricated`](check_harness.py#L89) | Mark a missing backend as blocked. |
| [`test_current_report_keeps_correctness_failures_and_still_prints`](check_harness.py#L146) | Produce a report that retains failed assertions. |
| [`test_current_report_printer_error_is_not_success`](check_harness.py#L152) | Propagate PDF printing errors. |
| [`test_current_report_refuses_to_mix_runs`](check_harness.py#L158) | Refuse a nonempty output folder for a new workflow. |
| [`test_current_report_uses_only_fresh_run_and_preserves_blocked_exit`](check_harness.py#L137) | Use fresh evidence and propagate a blocked exit status. |
| [`test_execution_crash_is_error_with_traceback`](check_harness.py#L73) | Record an execution crash and traceback. |
| [`test_existing_run_is_not_overwritten`](check_harness.py#L102) | Protect an existing case output from overwrite. |
| [`test_geometry_detector_accepts_control_and_rejects_displaced_parts`](check_harness.py#L47) | Distinguish aligned components from deliberately displaced ones. |
| [`test_missing_input_is_blocked`](check_harness.py#L82) | Classify missing inputs as blocked. |
| [`test_multi_ptm_inventory_detects_lost_observation_wrong_dataset_and_shape`](check_harness.py#L16) | Detect a lost observation, wrong dataset or wrong shape. |
| [`test_multi_ptm_separation_detects_overlap_stroke_and_missing_identity`](check_harness.py#L29) | Detect overlaps, stroke interference and missing component identity. |
| [`test_nonfinite_evidence_remains_explicit_and_valid_json`](check_harness.py#L96) | Encode nonfinite evidence explicitly in valid JSON. |
| [`test_observer_preserves_payload_and_markup`](check_harness.py#L109) | Verify observation leaves payload and viewer markup intact. |

</details>

<details>
<summary>enrichment-numerical (4 tests)</summary>

| Test | What it checks |
| --- | --- |
| [`test_formula_sign_zero_missing_degenerate`](check_pathway_enrichment.py#L45) | Exercise positive, negative, zero, missing and degenerate normalization cases. |
| [`test_frozen_experimental_exact_seeded_ES_NES`](check_pathway_enrichment.py#L32) | Compare seeded enrichment scores and normalized scores with frozen expected values. |
| [`test_missing_values_and_unique_gene_threshold`](check_pathway_enrichment.py#L52) | Check missing values and the minimum unique-gene threshold. |
| [`test_retry_support_failure`](check_pathway_enrichment.py#L57) | Exhaust bootstrap sampling retries and verify the missing score and diagnostics. |

</details>

<details>
<summary>enrichment-api (9 tests)</summary>

| Test | What it checks |
| --- | --- |
| [`test_adapters_reordered_columns_and_absent_input_comparison`](check_pathway_enrichment.py#L112) | Adapt reordered columns and an absent input comparison. |
| [`test_ambiguous_peptides_and_groups_are_explicit`](check_pathway_enrichment.py#L106) | Represent ambiguous peptides and protein groups explicitly. |
| [`test_cancellation_limits_and_organism_mismatch`](check_pathway_enrichment.py#L119) | Exercise cancellation, limits and organism mismatch handling. |
| [`test_comparison_specific_protein_max_signed_ties_and_missing`](check_pathway_enrichment.py#L83) | Check per-comparison protein maxima, signed ties and missing values. |
| [`test_missing_optional_identity_is_not_a_shared_nan_event`](check_pathway_enrichment.py#L65) | Keep records with missing optional identity from collapsing into one event. |
| [`test_normalized_ptm_adapter_and_view_metadata_independence`](check_pathway_enrichment.py#L71) | Check the normalized PTM adapter independently of view metadata. |
| [`test_ptm_independence_and_session_ownership`](check_pathway_enrichment.py#L91) | Keep PTM observations independent and results owned by their session. |
| [`test_shared_measurement_dedup_and_conflicts`](check_pathway_enrichment.py#L100) | Deduplicate shared measurements and detect conflicts. |
| [`test_unknown_zero_empty_and_stable_collection_ranks`](check_pathway_enrichment.py#L127) | Check unknown, zero and empty input cases and stable collection ranking. |

</details>

<details>
<summary>enrichment-views (8 tests)</summary>

| Test | What it checks |
| --- | --- |
| [`test_absent_comparison_has_no_first_available_fallback`](check_enrichment_ui.py#L65) | Preserve an absent requested comparison. |
| [`test_comparison_union_preserves_unicode_and_scale_distinctions`](check_enrichment_ui.py#L27) | Keep distinct Unicode names and scales in the comparison union. |
| [`test_explicit_missing_protein_comparison_keeps_numeric_validation`](check_enrichment_ui.py#L86) | Validate numeric input even when a protein comparison is explicitly missing. |
| [`test_multi_sign_independent_winners_and_selected_set`](check_enrichment_ui.py#L45) | Check independent winners for multiple signs and the selected comparison set. |
| [`test_ptm_only_mapping_profile_round_trip_and_invalid_auxiliary_fields`](check_enrichment_ui.py#L33) | Round-trip PTM-only mapping profiles and reject invalid auxiliary fields. |
| [`test_reordered_and_intentionally_missing_upload_coverage`](check_enrichment_ui.py#L69) | Handle reordered uploads and intentionally missing comparisons. |
| [`test_separate_upload_ids_and_comparison_coverage`](check_enrichment_ui.py#L78) | Track upload IDs and comparison coverage separately. |
| [`test_ties_follow_original_order_missing_and_zero`](check_enrichment_ui.py#L54) | Resolve ties in original order and handle missing values and zero. |

</details>

<details>
<summary>enrichment-jobs (6 tests)</summary>

| Test | What it checks |
| --- | --- |
| [`test_dataset_removal_and_replacement_invalidate_old_generation`](check_enrichment_ui.py#L150) | Invalidate earlier results after removal or replacement. |
| [`test_independent_ptm_background_and_cached_switch`](check_enrichment_ui.py#L130) | Check independent PTM background work and cached view switching. |
| [`test_input_submit_once_and_cheap_table_navigation`](check_enrichment_ui.py#L93) | Submit once and navigate the results table without repeating the work. |
| [`test_native_backend_submission_integration_and_no_viewer_state`](check_enrichment_ui.py#L117) | Submit through the native backend independently of viewer state. |
| [`test_replacement_reset_failure_and_no_cross_session_result`](check_enrichment_ui.py#L105) | Handle replacement, reset and failure while isolating sessions. |
| [`test_worker_admission_stays_bounded_during_cancellation`](check_enrichment_ui.py#L164) | Keep worker admission bounded during cancellation. |

</details>

<details>
<summary>multi-ptm-input (14 tests)</summary>

| Test | What it checks |
| --- | --- |
| [`test_ambiguous_or_unsafe_second_dataset_settings_fail`](check_multi_ptm_input.py#L193) | Reject ambiguous or unsafe settings for the second dataset. |
| [`test_engine_configs_keep_per_dataset_values_shapes_and_tooltips_owned`](check_multi_ptm_input.py#L115) | Keep each dataset's values, shapes and tooltips in its engine configuration. |
| [`test_metabolite_only_settings_require_metabolite_comparisons`](check_multi_ptm_input.py#L35) | Require comparisons for metabolite-only settings. |
| [`test_pooled_stats_and_kinase_tables_preserve_observations_and_type_boundaries`](check_multi_ptm_input.py#L126) | Keep observations and modification types distinct in pooled statistics and kinase tables. |
| [`test_processing_annotations_retain_upload_identity_and_display_metadata`](check_multi_ptm_input.py#L84) | Retain upload identity and display metadata during annotation. |
| [`test_ptm_only_mapping_requires_a_gene_name_for_each_row`](check_multi_ptm_input.py#L47) | Require a gene name on every PTM-only mapping row. |
| [`test_ptm_only_species_filter_accepts_known_isoform_bases`](check_multi_ptm_input.py#L105) | Accept known isoform base accessions during PTM-only species filtering. |
| [`test_second_slot_maps_by_role_and_preserves_its_own_column_order`](check_multi_ptm_input.py#L64) | Map the second upload by role with its own column order. |
| [`test_settings_version_one_remains_readable`](check_multi_ptm_input.py#L158) | Read version-one settings. |
| [`test_species_filter_keeps_source_row_identity_aligned`](check_multi_ptm_input.py#L94) | Keep source row identity aligned after species filtering. |
| [`test_third_slot_maps_independently_and_keeps_its_shape_and_identity`](check_multi_ptm_input.py#L73) | Map a third upload independently and preserve its shape and identity. |
| [`test_two_phosphorylation_files_at_same_site_keep_two_kinase_index_entries`](check_multi_ptm_input.py#L139) | Keep two kinase index entries for same-site phosphorylation from two files. |
| [`test_version_four_settings_store_and_restore_third_dataset_mappings`](check_multi_ptm_input.py#L177) | Restore third-dataset mappings from version-four settings. |
| [`test_version_two_settings_store_second_mapping_and_display_controls`](check_multi_ptm_input.py#L165) | Restore the second mapping and display controls from version-two settings. |

</details>

<details>
<summary>custom-ptm-layout (9 tests)</summary>

| Test | What it checks |
| --- | --- |
| [`test_additional_observation_uses_an_unoccupied_saved_slot`](check_custom_ptm_layout.py#L38) | Place an additional observation in an unoccupied saved slot. |
| [`test_cst_selected_member_takes_priority_over_original_candidates`](check_custom_ptm_layout.py#L16) | Prefer the explicitly selected CST member over original candidates. |
| [`test_export_import_saves_only_portable_layout_and_reads_legacy`](check_custom_ptm_layout.py#L65) | Export portable layout fields and import legacy layouts. |
| [`test_figure_inventory_includes_nonphosphorylation_without_kinase_annotations`](check_custom_ptm_layout.py#L98) | Include non-phosphorylation records without kinase annotations in Figure Creation. |
| [`test_hidden_disabled_fewer_and_recovered_observations`](check_custom_ptm_layout.py#L53) | Exercise layouts with hidden, disabled, fewer and recovered observations. |
| [`test_malformed_positions_are_rejected_without_losing_safe_entries`](check_custom_ptm_layout.py#L83) | Discard malformed coordinates while retaining valid placements. |
| [`test_repeated_protein_nodes_have_independent_relative_positions`](check_custom_ptm_layout.py#L46) | Store independent offsets for repeated protein nodes. |
| [`test_shiny_tuple_arrays_keep_positions_and_protein_identifiers`](check_custom_ptm_layout.py#L90) | Read Shiny tuple arrays without losing coordinates or protein IDs. |
| [`test_three_moved_positions_apply_to_four_new_ranked_observations`](check_custom_ptm_layout.py#L31) | Apply three saved positions to a new inventory of four ranked observations. |

</details>
