from functools import partial
from pathlib import Path

from ..driver import Driver, Stage
from ..io.reads import Library
from ..tools import Tools
from . import protein2genome, transcripts_assemble, transcripts_merge
from .common import EvidenceInputs


def required_tools(libraries: list[Library], related: Path | None) -> set[str]:
    tools = {"miniprot", "samtools", "sort", "stringtie"}
    if any(library.short_reads for library in libraries):
        tools |= {"hisat2", "hisat2-build"}
    if related or any(library.kind in {"mix", "isoseq"} for library in libraries):
        tools.add("minimap2")
    return tools


def prepare(
    driver: Driver, config: EvidenceInputs, tools: Tools, genome: Path, proteins: Path | None,
    libraries: list[Library], manifest: Path | None, related: Path | None,
) -> dict[str, Path]:
    genome_input = {genome.name: genome}
    assembly_inputs = genome_input.copy()
    if any(library.short_reads for library in libraries):
        index = transcripts_assemble.index_files(genome)
        build_index = partial(tools.run, "hisat2-build", config.genome, f"{config.genome}.hst")
        _run(driver, "align-build", build_index, genome_input, index, index)
        assembly_inputs.update({name: driver.root / name for name in index})

    if related:
        assembly_inputs["related-transcripts"] = related
    if manifest:
        assembly_inputs["rna-manifest.txt"] = manifest
    for library in libraries:
        for mate, path in enumerate(library.paths, 1):
            assembly_inputs[f"{library.prefix}.read{mate}"] = path
    bams = transcripts_assemble.sample_bams(libraries, related)
    gtfs = transcripts_assemble.sample_gtfs(bams)
    _run(driver, "transcripts_assemble", partial(transcripts_assemble.run, config, tools, libraries, related),
         assembly_inputs, bams + gtfs, bams)
    aligned = {name: driver.root / name for name in bams + gtfs}
    merged = config.file("merged.gtf").name
    junctions = config.file("junc.bed").name
    _run(driver, "transcripts_merge", partial(transcripts_merge.run, config, tools, bams, gtfs),
         genome_input | aligned, (merged, junctions), (merged,))
    unique = config.unique_proteins.name
    palign = config.protein_alignment.name
    names = [*gtfs, merged, junctions, palign]
    if proteins is None:
        _run(driver, "protein2genome.align", Path(palign).touch, {}, (palign,))
    else:
        _run(driver, "protein2genome.deduplicate", partial(protein2genome.deduplicate, config, tools),
             {proteins.name: proteins}, (unique,), (unique,))
        _run(driver, "protein2genome.align", partial(protein2genome.align, config, tools),
             genome_input | {unique: driver.root / unique}, (palign,))
        names.append(unique)
    return {name: driver.root / name for name in names}


def _run(driver: Driver, name: str, action, inputs: dict[str, Path],
         outputs: tuple[str, ...], nonempty: tuple[str, ...] = ()) -> None:
    driver.run(Stage(name, action, inputs, dict(zip(outputs, outputs, strict=True)), frozenset(nonempty)))
