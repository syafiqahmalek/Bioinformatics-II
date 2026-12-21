from io import StringIO
from time import perf_counter

import pandas as pd
import streamlit as st
from Bio import Entrez, SeqIO

Entrez.email = "syafiqah-05@graduate.utm.my"


SAMPLE_GENOMES = {
    "Escherichia phage lambda (NC_001416.1)": "NC_001416.1",
    "Escherichia phage phiX174 (NC_001422.1)": "NC_001422.1",
}


def fetch_genome(accession):
    """Download one nucleotide FASTA record from NCBI."""
    accession = accession.strip()
    if not accession:
        raise ValueError("Please enter an NCBI accession.")

    handle = Entrez.efetch(
        db="nuccore",
        id=accession,
        rettype="fasta",
        retmode="text",
    )
    try:
        record = SeqIO.read(handle, "fasta")
    finally:
        handle.close()

    sequence = str(record.seq).upper()
    if not sequence:
        raise ValueError("NCBI returned an empty genome sequence.")

    gc_percent = (
        (sequence.count("G") + sequence.count("C")) / len(sequence) * 100
    )
    return {
        "accession": accession,
        "description": record.description,
        "sequence": sequence,
        "length": len(sequence),
        "gc_percent": gc_percent,
    }


def revcomp(seq):
    """Return the reverse complement of a DNA sequence."""
    translation = str.maketrans("ACGTN", "TGCAN")
    return seq.upper().translate(translation)[::-1]


def naive(pattern, text):
    """Return every zero-based offset where pattern occurs in text."""
    offsets = []
    if not pattern or len(pattern) > len(text):
        return offsets

    for index in range(len(text) - len(pattern) + 1):
        if text[index:index + len(pattern)] == pattern:
            offsets.append(index)
    return offsets


def boyer_moore(pattern, text):
    """Boyer-Moore using the bad-character rule."""
    offsets = []
    if not pattern or len(pattern) > len(text):
        return offsets

    last_position = {base: index for index, base in enumerate(pattern)}
    pattern_length = len(pattern)
    text_index = 0

    while text_index <= len(text) - pattern_length:
        pattern_index = pattern_length - 1

        while (
            pattern_index >= 0
            and pattern[pattern_index] == text[text_index + pattern_index]
        ):
            pattern_index -= 1

        if pattern_index < 0:
            offsets.append(text_index)
            # Move one position to allow overlapping matches.
            text_index += 1
        else:
            mismatched_base = text[text_index + pattern_index]
            last = last_position.get(mismatched_base, -1)
            shift = max(1, pattern_index - last)
            text_index += shift

    return offsets


def read_fastq(uploaded_file):
    """Read FASTQ records and return (read name, DNA sequence) pairs."""
    try:
        raw_text = uploaded_file.getvalue().decode("utf-8")
    except UnicodeDecodeError as error:
        raise ValueError("The uploaded FASTQ file must be a UTF-8 text file.") from error

    records = []
    try:
        for record in SeqIO.parse(StringIO(raw_text), "fastq"):
            name = record.id
            sequence = str(record.seq).upper()
            if sequence:
                records.append((name, sequence))
    except Exception as error:
        raise ValueError(f"Unable to read the FASTQ file: {error}") from error

    if not records:
        raise ValueError("No valid FASTQ reads were found in the uploaded file.")

    return records


def match_one_read(name, read, genome, algorithm):
    """Match a read and its reverse complement against the genome."""
    search_function = naive if algorithm == "Naive" else boyer_moore

    forward_offsets = search_function(read, genome)
    reverse_sequence = revcomp(read)
    reverse_offsets = search_function(reverse_sequence, genome)

    if forward_offsets and reverse_offsets:
        strand = "Both"
    elif forward_offsets:
        strand = "Forward"
    elif reverse_offsets:
        strand = "Reverse"
    else:
        strand = "No match"

    return {
        "Read name": name,
        "Read": read,
        "Reverse complement": reverse_sequence,
        "Forward offsets": forward_offsets,
        "Reverse offsets": reverse_offsets,
        "Match count": len(forward_offsets) + len(reverse_offsets),
        "Strand": strand,
    }


def run_matching(reads, genome, algorithm):
    """Run one matching algorithm over all reads and measure its time."""
    results = []
    start = perf_counter()

    for name, sequence in reads:
        results.append(match_one_read(name, sequence, genome, algorithm))

    elapsed = perf_counter() - start
    return results, elapsed


def result_table(results):
    """Create the downloadable/displayable per-read results table."""
    rows = []
    for result in results:
        forward_offsets = result["Forward offsets"]
        reverse_offsets = result["Reverse offsets"]

        offset_parts = []
        if forward_offsets:
            offset_parts.append(
                "Forward: " + ", ".join(map(str, forward_offsets))
            )
        if reverse_offsets:
            offset_parts.append(
                "Reverse: " + ", ".join(map(str, reverse_offsets))
            )

        rows.append({
            "Read name": result["Read name"],
            "Strand": result["Strand"],
            "Match count": result["Match count"],
            "Offsets": " | ".join(offset_parts) if offset_parts else "",
        })
    return pd.DataFrame(rows)


def draw_read_match(read, genome, offset, strand):
    """Display a selected read beneath the matching genome segment."""
    start = max(0, offset - 20)
    end = min(len(genome), offset + len(read) + 20)
    context = genome[start:end]
    left_padding = " " * (offset - start)

    st.write(f"**Genome positions {start}–{end - 1} (zero-based):**")
    st.code(context, language="text")
    st.write(f"**{strand} read match at offset {offset}:**")
    st.code(left_padding + read, language="text")


def render_genome_tab():
    st.subheader("Tab 1 · Genome")
    st.write(
        "Choose one of the sample genomes or enter another NCBI nucleotide "
        "accession. The downloaded genome is shared with the Matching and "
        "Report tabs during this Streamlit session."
    )

    choice = st.selectbox(
        "Sample genome",
        ["Escherichia phage lambda (NC_001416.1)",
         "Escherichia phage phiX174 (NC_001422.1)",
         "Enter an accession manually"],
        key="lab3_genome_choice",
    )

    if choice == "Enter an accession manually":
        accession = st.text_input(
            "NCBI accession",
            placeholder="e.g. NC_001416.1",
            key="lab3_manual_accession",
        )
    else:
        accession = SAMPLE_GENOMES[choice]

    if st.button("Fetch genome", type="primary", key="lab3_fetch_genome"):
        try:
            with st.spinner("Retrieving genome from NCBI..."):
                genome_data = fetch_genome(accession)
            st.session_state["lab3_genome"] = genome_data
            st.success("Genome retrieved successfully.")
        except Exception as error:
            st.error(f"Unable to retrieve this accession: {error}")

    genome_data = st.session_state.get("lab3_genome")
    if genome_data:
        st.divider()
        st.write("**Description:**", genome_data["description"])
        col1, col2 = st.columns(2)
        col1.metric("Genome length", f'{genome_data["length"]:,} bases')
        col2.metric("GC content", f'{genome_data["gc_percent"]:.2f}%')
        st.caption(f'Accession: {genome_data["accession"]}')


def render_matching_tab():
    st.subheader("Tab 2 · Matching")
    genome_data = st.session_state.get("lab3_genome")

    if not genome_data:
        st.info("Please fetch a genome in the Genome tab first.")
        return

    uploaded_file = st.file_uploader(
        "Upload lambda_sim_reads.fastq",
        type=["fastq", "fq", "txt"],
        key="lab3_fastq_upload",
    )
    read_limit = st.number_input(
        "Number of reads to match",
        min_value=1,
        max_value=15000,
        value=100,
        step=1,
        key="lab3_read_limit",
    )
    algorithm_choice = st.radio(
        "Matching algorithm",
        ["Naive", "Boyer–Moore", "Both"],
        horizontal=True,
        key="lab3_algorithm_choice",
    )

    if uploaded_file is None:
        st.info("Upload the FASTQ file supplied on eLearning to continue.")
        return

    try:
        all_reads = read_fastq(uploaded_file)
    except ValueError as error:
        st.error(str(error))
        return

    st.caption(f"{len(all_reads):,} valid reads found in the uploaded file.")
    reads = all_reads[:int(read_limit)]

    if st.button("Run matching", type="primary", key="lab3_run_matching"):
        genome = genome_data["sequence"]
        algorithms = (
            ["Naive", "Boyer–Moore"]
            if algorithm_choice == "Both"
            else [algorithm_choice]
        )

        stored = {}
        for algorithm in algorithms:
            function_name = "Naive" if algorithm == "Naive" else "Boyer–Moore"
            with st.spinner(f"Running {function_name}..."):
                results, elapsed = run_matching(reads, genome, function_name)
            stored[function_name] = {
                "results": results,
                "elapsed": elapsed,
                "table": result_table(results),
            }

        st.session_state["lab3_results"] = stored
        st.session_state["lab3_read_names"] = [name for name, _ in reads]
        st.session_state["lab3_read_sequences"] = [seq for _, seq in reads]
        st.session_state["lab3_algorithm_used"] = algorithm_choice
        st.success("Matching completed.")

    stored = st.session_state.get("lab3_results")
    if not stored:
        return

    st.divider()
    if len(stored) == 2:
        left, right = st.columns(2)
        for column, algorithm in zip((left, right), ("Naive", "Boyer–Moore")):
            with column:
                st.markdown(f"**{algorithm}**")
                st.metric("Execution time", f'{stored[algorithm]["elapsed"]:.4f} s')
                st.dataframe(stored[algorithm]["table"], use_container_width=True)
    else:
        algorithm = next(iter(stored))
        st.metric("Execution time", f'{stored[algorithm]["elapsed"]:.4f} s')
        st.dataframe(stored[algorithm]["table"], use_container_width=True)

    st.subheader("Visualise one read")
    names = st.session_state["lab3_read_names"]
    selected_name = st.selectbox(
        "Choose a read",
        names,
        key="lab3_selected_read",
    )
    selected_index = names.index(selected_name)
    selected_sequence = st.session_state["lab3_read_sequences"][selected_index]

    display_algorithm = st.selectbox(
        "Algorithm result to display",
        list(stored.keys()),
        key="lab3_display_algorithm",
    )
    selected_result = stored[display_algorithm]["results"][selected_index]

    if selected_result["Forward offsets"]:
        draw_read_match(
            selected_sequence,
            genome_data["sequence"],
            selected_result["Forward offsets"][0],
            "Forward",
        )
    elif selected_result["Reverse offsets"]:
        draw_read_match(
            revcomp(selected_sequence),
            genome_data["sequence"],
            selected_result["Reverse offsets"][0],
            "Reverse-complement",
        )
    else:
        st.warning("This read does not match the selected genome.")


def render_report_tab():
    st.subheader("Tab 3 · Report")
    genome_data = st.session_state.get("lab3_genome")
    stored = st.session_state.get("lab3_results")

    if not genome_data:
        st.info("Fetch a genome in the Genome tab first.")
        return
    if not stored:
        st.info("Run matching in the Matching tab first.")
        return

    st.write("**Genome:**", genome_data["description"])
    st.write("**Accession:**", genome_data["accession"])
    st.write("**Number of reads:**", len(st.session_state["lab3_read_names"]))
    st.write("**Algorithm:**", st.session_state["lab3_algorithm_used"])

    for algorithm, data in stored.items():
        st.divider()
        st.markdown(f"### {algorithm}")
        results = data["results"]

        forward_only = sum(r["Strand"] == "Forward" for r in results)
        reverse_only = sum(r["Strand"] == "Reverse" for r in results)
        both = sum(r["Strand"] == "Both" for r in results)
        unmatched = sum(r["Strand"] == "No match" for r in results)
        total = len(results)
        matched = total - unmatched

        col1, col2, col3, col4 = st.columns(4)
        col1.metric("Matched", f"{matched} ({matched / total * 100:.1f}%)")
        col2.metric("Unmatched", f"{unmatched} ({unmatched / total * 100:.1f}%)")
        col3.metric("Forward only", forward_only)
        col4.metric("Reverse only", reverse_only)

        st.write(f"**Both strands found:** {both}")
        st.write(f"**Execution time:** {data['elapsed']:.4f} seconds")
        st.dataframe(data["table"], use_container_width=True)

        csv_data = data["table"].to_csv(index=False).encode("utf-8")
        st.download_button(
            f"Download {algorithm} results as CSV",
            data=csv_data,
            file_name=f"sequence_matching_{algorithm.lower().replace('–', '').replace(' ', '_')}.csv",
            mime="text/csv",
            key=f"lab3_download_{algorithm}",
        )

    if "Naive" in stored and "Boyer–Moore" in stored:
        naive_offsets = [
            (r["Forward offsets"], r["Reverse offsets"])
            for r in stored["Naive"]["results"]
        ]
        bm_offsets = [
            (r["Forward offsets"], r["Reverse offsets"])
            for r in stored["Boyer–Moore"]["results"]
        ]
        if naive_offsets == bm_offsets:
            st.success("Check passed: both algorithms returned the same offsets.")
        else:
            st.error("The algorithms returned different offsets. Check the implementation.")


def render_lab3():
    """Render the complete Sequence Matching lab inside the main course app."""
    st.header("Lab 3 - Sequence Matching")
    st.write(
        "Retrieve a genome from NCBI, match FASTQ reads using Naive or "
        "Boyer–Moore, and generate a downloadable report."
    )

    genome_tab, matching_tab, report_tab = st.tabs(
        ["1. Genome", "2. Matching", "3. Report"]
    )

    with genome_tab:
        render_genome_tab()

    with matching_tab:
        render_matching_tab()

    with report_tab:
        render_report_tab()