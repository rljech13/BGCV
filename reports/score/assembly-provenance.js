'use strict';

const BGCVAssemblies = (() => {
  const records = [{"id":"GCF_047663525.1","scope":"Study assembly","species":"Anas platyrhynchos","accession":"GCF_047663525.1","assembly_url":"https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_047663525.1/","fasta":"","fasta_url":"","fasta_sha256":"","source":"Saved score table"},{"id":"GCF_054131305.1","scope":"Study assembly","species":"Coturnix japonica","accession":"GCF_054131305.1","assembly_url":"https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_054131305.1/","fasta":"","fasta_url":"","fasta_sha256":"","source":"Saved score table"},{"id":"GCF_036370855.1","scope":"Study assembly","species":"Dromaius novaehollandiae","accession":"GCF_036370855.1","assembly_url":"https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_036370855.1/","fasta":"","fasta_url":"","fasta_sha256":"","source":"Saved score table"},{"id":"GCF_016699485.2","scope":"Study assembly","species":"Gallus gallus","accession":"GCF_016699485.2","assembly_url":"https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_016699485.2/","fasta":"","fasta_url":"","fasta_sha256":"","source":"Saved score table"},{"id":"GCF_905368555.1","scope":"Study assembly","species":"Meleagris gallopavo","accession":"GCF_905368555.1","assembly_url":"https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_905368555.1/","fasta":"","fasta_url":"","fasta_sha256":"","source":"Saved score table"},{"id":"GCA_045791835.1","scope":"Study assembly","species":"Pavo cristatus","accession":"GCA_045791835.1","assembly_url":"https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_045791835.1/","fasta":"","fasta_url":"","fasta_sha256":"","source":"Saved score table"},{"id":"GCF_048771995.1","scope":"Study assembly","species":"Taeniopygia guttata","accession":"GCF_048771995.1","assembly_url":"https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_048771995.1/","fasta":"","fasta_url":"","fasta_sha256":"","source":"Saved score table"},{"id":"GCF_030867095.1","scope":"Study assembly","species":"Alligator mississippiensis","accession":"GCF_030867095.1","assembly_url":"https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_030867095.1/","fasta":"","fasta_url":"","fasta_sha256":"","source":"Saved score table"},{"id":"GCF_035594765.1","scope":"Study assembly","species":"Anolis carolinensis","accession":"GCF_035594765.1","assembly_url":"https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_035594765.1/","fasta":"GCF_035594765.1_rAnoCar3.1.pri_genomic.fna.gz","fasta_url":"https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/035/594/765/GCF_035594765.1_rAnoCar3.1.pri/GCF_035594765.1_rAnoCar3.1.pri_genomic.fna.gz","fasta_sha256":"bb5e22f5db64681fd6a05499e859526fb82f8c789b5a40d7bf88e8351b7d300b","source":"Verified manuscript genome inputs"},{"id":"GCF_015237465.2","scope":"Study assembly","species":"Chelonia mydas","accession":"GCF_015237465.2","assembly_url":"https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_015237465.2/","fasta":"","fasta_url":"","fasta_sha256":"","source":"Saved score table"},{"id":"GCF_000001405.40","scope":"Study assembly","species":"Homo sapiens","accession":"GCF_000001405.40","assembly_url":"https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000001405.40/","fasta":"","fasta_url":"","fasta_sha256":"","source":"Saved score table"},{"id":"GCF_027887165.2","scope":"Study assembly","species":"Monodelphis domestica","accession":"GCF_027887165.2","assembly_url":"https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_027887165.2/","fasta":"","fasta_url":"","fasta_sha256":"","source":"Saved score table"},{"id":"GCF_040938575.1","scope":"Study assembly","species":"Ambystoma mexicanum","accession":"GCF_040938575.1","assembly_url":"https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_040938575.1/","fasta":"","fasta_url":"","fasta_sha256":"","source":"Saved score table"},{"id":"GCF_052040795.2","scope":"Study assembly","species":"Danio rerio","accession":"GCF_052040795.2","assembly_url":"https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_052040795.2/","fasta":"","fasta_url":"","fasta_sha256":"","source":"Saved score table"},{"id":"GCF_040954835.1","scope":"Study assembly","species":"Lepisosteus oculatus","accession":"GCF_040954835.1","assembly_url":"https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_040954835.1/","fasta":"","fasta_url":"","fasta_sha256":"","source":"Saved score table"},{"id":"GCF_019279795.1","scope":"Study assembly","species":"Protopterus annectens","accession":"GCF_019279795.1","assembly_url":"https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_019279795.1/","fasta":"GCF_019279795.1_PAN1.0_genomic.fna.gz","fasta_url":"https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/019/279/795/GCF_019279795.1_PAN1.0/GCF_019279795.1_PAN1.0_genomic.fna.gz","fasta_sha256":"33e5ee37b8d64b643e9fcbf86f1285496be9c4c34f9dcf30e503b51fdbf15d27","source":"Verified manuscript genome inputs"},{"id":"GCF_902713615.2","scope":"Study assembly","species":"Scyliorhinus canicula","accession":"GCF_902713615.2","assembly_url":"https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_902713615.2/","fasta":"GCF_902713615.2_sScyCan1.2_genomic.fna.gz","fasta_url":"https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/902/713/615/GCF_902713615.2_sScyCan1.2/GCF_902713615.2_sScyCan1.2_genomic.fna.gz","fasta_sha256":"aaf369aaa21a3579077084a359f3145e5f8f9cd5c32b6f09a6249dd31ccd0c46","source":"Verified manuscript genome inputs"},{"id":"GCA_027917375.1","scope":"Alternate model source","species":"Monodelphis domestica","accession":"GCA_027917375.1","assembly_url":"https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_027917375.1/","fasta":"","fasta_url":"","fasta_sha256":"","source":"Saved score table"},{"id":"GCA_037218355.1","scope":"Alternate model source","species":"Anas platyrhynchos","accession":"GCA_037218355.1","assembly_url":"https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_037218355.1/","fasta":"","fasta_url":"","fasta_sha256":"","source":"Saved score table"},{"id":"local_CLR_contig_74775","scope":"Alternate model source","species":"Meleagris gallopavo","accession":"","assembly_url":"","fasta":"","fasta_url":"","fasta_sha256":"","source":"Saved score table"},{"id":"GCA_965225075.1","scope":"Alternate model source","species":"Pavo cristatus","accession":"GCA_965225075.1","assembly_url":"https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_965225075.1/","fasta":"","fasta_url":"","fasta_sha256":"","source":"Saved score table"},{"id":"GCA_990024064.1","scope":"Alternate model source","species":"Anas platyrhynchos","accession":"GCA_990024064.1","assembly_url":"https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_990024064.1/","fasta":"","fasta_url":"","fasta_sha256":"","source":"Saved candidate table"},{"id":"GCA_053542945.1","scope":"Alternate model source","species":"Anas platyrhynchos","accession":"GCA_053542945.1","assembly_url":"https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_053542945.1/","fasta":"","fasta_url":"","fasta_sha256":"","source":"Saved candidate table"},{"id":"GCF_001577835.2","scope":"Alternate model source","species":"Coturnix japonica","accession":"GCF_001577835.2","assembly_url":"https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_001577835.2/","fasta":"","fasta_url":"","fasta_sha256":"","source":"Saved candidate table"}];
  const byId = new Map(records.map(row => [row.id,row]));

  function add(parent, tag, text) {
    const node = document.createElement(tag);
    if (text) node.textContent = text;
    parent.append(node);
    return node;
  }

  function link(parent, text, url) {
    const anchor = add(parent,'a',text);
    anchor.href = url;
    return anchor;
  }

  function assembly(parent, record) {
    if (record?.assembly_url) link(parent,record.accession,record.assembly_url);
    else parent.textContent=record?.accession || record?.id || 'Unrecorded';
  }

  function files(parent, record) {
    if (record.fasta) {
      add(parent,'dt','Genome FASTA');
      const value=add(parent,'dd');
      if (record.fasta_url) link(value,record.fasta,record.fasta_url);
      else value.textContent=record.fasta;
    }
    if (record.fasta_sha256) {
      add(parent,'dt','Genome FASTA SHA-256');
      add(add(parent,'dd'),'code',record.fasta_sha256);
    }
  }

  function renderIndex() {
    const body=document.getElementById('assembly-rows');
    if (body.childElementCount) return;
    for (const record of records) {
      const tr=add(body,'tr');
      add(tr,'td',record.scope);
      add(tr,'td',record.species);
      const accession=add(tr,'td');
      if (record.accession) assembly(accession,record);
      else accession.textContent='—';
      add(tr,'th',record.id).scope='row';
      const provenance=add(tr,'td');
      add(provenance,'div',record.source);
      if (record.fasta || record.fasta_sha256) {
        const details=add(provenance,'details');
        add(details,'summary','Verified genome FASTA');
        const fields=add(details,'dl');
        fields.className='assembly-inputs';
        files(fields,record);
      }
    }
  }

  function addModelInputs(parent, row) {
    const dataset=byId.get(row.assembly);
    if (!dataset) return;
    const details=add(parent,'details');
    add(details,'summary','Assembly and input files');
    const fields=add(details,'dl');
    fields.className='assembly-inputs';
    add(fields,'dt','Study assembly');
    assembly(add(fields,'dd'),dataset);
    files(fields,dataset);
    if (row.model_assembly_or_source && row.model_assembly_or_source!==row.assembly) {
      add(fields,'dt','Coding-model source');
      assembly(add(fields,'dd'),byId.get(row.model_assembly_or_source));
    }
  }

  return {renderIndex,addModelInputs};
})();
