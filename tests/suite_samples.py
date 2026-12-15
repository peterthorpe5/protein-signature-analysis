"""Generate small synthetic companion resources for integration tests."""

from __future__ import annotations

from pathlib import Path

import duckdb


def make_e3(*, root: Path) -> Path:
    """Build a small release with one explicit membership and one tissue value.

    Args:
        root: New private testing directory.

    Returns:
        Primary E3 database path.
    """
    path = root / "duckdb" / "e3_integrated_resource.duckdb"
    path.parent.mkdir(parents=True)
    with duckdb.connect(database=str(path)) as db:
        db.execute("""
            CREATE TABLE hierarchical_membership (
                group_id VARCHAR, species VARCHAR, raw_identifier VARCHAR,
                parsed_accession VARCHAR
            );
            INSERT INTO hierarchical_membership VALUES
                ('N0.HOG0000000', 'Species_B', 'ctrl01', 'ctrl01'),
                ('N0.HOG0000001', 'Species_A', 'fbox01', 'fbox01');
            CREATE TABLE final_evolutionary_candidate_prioritisation (
                primary_group_id VARCHAR, final_evolutionary_rank INTEGER,
                prestructure_evolutionary_group_rank INTEGER
            );
            INSERT INTO final_evolutionary_candidate_prioritisation VALUES
                ('N0.HOG0000000', 2, 1), ('N0.HOG0000001', 1, 2);
            CREATE TABLE candidate_expression_summary (
                cluster_id VARCHAR, member_accession VARCHAR, species_column VARCHAR,
                mapping_status VARCHAR, broad_expression_supported BOOLEAN
            );
            INSERT INTO candidate_expression_summary VALUES
                ('demo', 'fbox01', 'Species_A', 'MAPPED_UNIQUE', true);
            CREATE TABLE candidate_expression_context_summary (
                cluster_id VARCHAR, primary_group_id VARCHAR, member_accession VARCHAR,
                member_identifier VARCHAR, species_column VARCHAR, gene_id VARCHAR,
                gene_name VARCHAR, experiment_accession VARCHAR, expression_unit VARCHAR,
                sample_or_condition VARCHAR, atlas_group_label VARCHAR, assay_ids VARCHAR,
                assay_count INTEGER, organism_part VARCHAR, developmental_stage VARCHAR,
                condition VARCHAR, expression_context VARCHAR, metadata_status VARCHAR,
                expression_value_statistic VARCHAR, expression_value DOUBLE,
                expression_minimum DOUBLE, expression_lower_quartile DOUBLE,
                expression_median DOUBLE, expression_upper_quartile DOUBLE,
                expression_maximum DOUBLE, expression_positive BOOLEAN
            );
            INSERT INTO candidate_expression_context_summary VALUES
                ('demo','N0.HOG0000001','fbox01','fbox01','Species_A','DEMO1','demo',
                'synthetic','TPM','g1','leaf control','test1',1,'leaf','adult','control',
                'leaf','OK','median',2,2,2,2,2,2,true);
        """)
    return path


def make_orthofinder(*, root: Path) -> Path:
    """Publish a genuine portable result from synthetic OrthoFinder text files.

    Args:
        root: Private directory on persistent storage, as required by the publisher.

    Returns:
        Completed result directory.
    """
    from orthofinder_results.pipeline import run_pipeline

    inputs = root / "Results_demo"
    output = root / "orthofinder"
    tree = "((fbox01:0.1,fbox02:0.2):0.1,fbox03:0.3)N0:0.0;\n"
    sequences = (
        (Path(__file__).parents[1] / "examples/minimal_e3/proteins.faa")
        .read_text(encoding="utf-8")
        .splitlines()
    )
    fasta = "".join(
        f"{header.split()[0]}\n{sequence}\n"
        for header, sequence in zip(sequences[0:6:2], sequences[1:6:2], strict=True)
    )
    files = {
        "Log.txt": "OrthoFinder version 2.5.5\nCommand Line: orthofinder -f Example\n",
        "WorkingDirectory/SpeciesIDs.txt": "0: Species_A.fa\n1: Species_B.faa\n",
        "WorkingDirectory/SequenceIDs.txt": "0_0: fbox01\n0_1: fbox02\n1_0: fbox03\n",
        "Orthogroups/Orthogroups.tsv": (
            "Orthogroup\tSpecies_A\tSpecies_B\nOG0000001\tfbox01, fbox02\tfbox03\n"
        ),
        "Phylogenetic_Hierarchical_Orthogroups/N0.tsv": (
            "HOG\tOG\tGene Tree Parent Clade\tSpecies_A\tSpecies_B\n"
            "N0.HOG0000001\tOG0000001\tN0\tfbox01, fbox02\tfbox03\n"
        ),
        "Species_Tree/SpeciesTree_rooted_node_labels.txt": "(Species_A:0.1,Species_B:0.2)N0:0.0;\n",
        "Gene_Trees/OG0000001_tree.txt": tree,
        "Resolved_Gene_Trees/OG0000001_tree.txt": tree,
        "Orthogroup_Sequences/OG0000001.fa": fasta,
        "MultipleSequenceAlignments/N0.HOG0000001.fa": fasta,
    }
    for name, content in files.items():
        path = inputs / name
        path.parent.mkdir(exist_ok=True, parents=True)
        path.write_text(data=content, encoding="utf-8")
    run_pipeline(
        results_dir=inputs,
        output_dir=output,
        run_id="synthetic-demo",
        work_dir=root / "work",
        alignment_dir=None,
        distance_source="AUTO",
        distance_group_type="AUTO",
        distance_hierarchy_node="N0",
        distance_max_groups=0,
        distance_max_members=10,
        parse_gene_trees=True,
        report_max_statistic_rows=100,
        report_max_groups=10,
        report_max_members=10,
        report_nearest_neighbours=2,
        resume=False,
        force=False,
        verbose=False,
    )
    return output
