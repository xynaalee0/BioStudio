import type { ChangeEvent, FormEvent } from "react";
import type { FixMode, PresetCase } from "../types";

interface SequenceInputPanelProps {
  presets: PresetCase[];
  activePresetId: string;
  sampleText: string;
  referenceText: string;
  cdsStart: number;
  minPhred: number;
  geneticCode: number;
  host: string;
  modes: FixMode[];
  loading: boolean;
  onSelectPreset: (preset: PresetCase) => void;
  onSampleChange: (val: string) => void;
  onReferenceChange: (val: string) => void;
  onCdsStartChange: (val: number) => void;
  onMinPhredChange: (val: number) => void;
  onGeneticCodeChange: (val: number) => void;
  onHostChange: (val: string) => void;
  onToggleMode: (mode: FixMode) => void;
  onAnalyzeOnly: () => void;
  onRunFix: () => void;
}

const MODE_LABELS: { id: FixMode; label: string }[] = [
  { id: "qc_clean", label: "QC Clean (adapters, low-Q tails, U->T, impute N)" },
  { id: "revert_variants", label: "Revert Deleterious Variants to Reference" },
  { id: "codon_repair", label: "Synonymous Codon Optimization" },
  { id: "crispr_design", label: "Design SpCas9 sgRNA & HDR Templates" },
];

const PRESET_SUBTITLES: Record<string, string> = {
  tp53_hotspot_and_qc: "QC + Nonsense",
  hbb_sickle_cell_snv: "FASTQ + SNV",
  cftr_frameshift_indel: "Frameshift Indel",
};

export function SequenceInputPanel({
  presets,
  activePresetId,
  sampleText,
  referenceText,
  cdsStart,
  minPhred,
  geneticCode,
  host,
  modes,
  loading,
  onSelectPreset,
  onSampleChange,
  onReferenceChange,
  onCdsStartChange,
  onMinPhredChange,
  onGeneticCodeChange,
  onHostChange,
  onToggleMode,
  onAnalyzeOnly,
  onRunFix,
}: SequenceInputPanelProps) {
  const handleFileUpload = (
    e: ChangeEvent<HTMLInputElement>,
    setter: (text: string) => void
  ) => {
    const file = e.target.files?.[0];
    if (!file) return;
    const reader = new FileReader();
    reader.onload = () => {
      if (typeof reader.result === "string") {
        setter(reader.result);
      }
    };
    reader.readAsText(file);
  };

  const handleSubmit = (e: FormEvent<HTMLFormElement>) => {
    e.preventDefault();
    onRunFix();
  };

  return (
    <section className="card" aria-labelledby="input-heading">
      <h2 id="input-heading">Sequence Inputs &amp; Repair</h2>

      {presets.length > 0 && (
        <div className="form-group">
          <span className="hint" id="preset-hint">
            Try a curated clinical gene demo:
          </span>
          <div className="preset-grid" role="group" aria-labelledby="preset-hint">
            {presets.map((p) => (
              <button
                key={p.id}
                type="button"
                className="preset-card"
                aria-pressed={activePresetId === p.id}
                onClick={() => onSelectPreset(p)}
              >
                <span className="preset-title">{p.id.split("_")[0].toUpperCase()}</span>
                <span className="preset-sub">{PRESET_SUBTITLES[p.id] || "Demo"}</span>
              </button>
            ))}
          </div>
        </div>
      )}

      <form onSubmit={handleSubmit}>
        <div className="form-group">
          <label htmlFor="sample-file">Upload Sample (FASTA / FASTQ / GenBank)</label>
          <input
            id="sample-file"
            type="file"
            accept=".fa,.fasta,.fq,.fastq,.gb,.gbk,.txt"
            onChange={(e) => handleFileUpload(e, onSampleChange)}
          />
        </div>

        <div className="form-group">
          <label htmlFor="sample-seq">Sample DNA Sequence</label>
          <span id="sample-help" className="hint">
            Raw DNA, FASTA, FASTQ, or GenBank sequence.
          </span>
          <textarea
            id="sample-seq"
            name="sample_text"
            className="dna-input"
            aria-describedby="sample-help"
            spellCheck={false}
            autoCapitalize="none"
            autoCorrect="off"
            required
            value={sampleText}
            onChange={(e) => onSampleChange(e.target.value)}
          />
        </div>

        <div className="form-group">
          <label htmlFor="ref-file">Upload Reference (Optional)</label>
          <input
            id="ref-file"
            type="file"
            accept=".fa,.fasta,.gb,.gbk,.txt"
            onChange={(e) => handleFileUpload(e, onReferenceChange)}
          />
        </div>

        <div className="form-group">
          <label htmlFor="ref-seq">Wild-Type Reference Sequence</label>
          <textarea
            id="ref-seq"
            name="reference_text"
            className="dna-input"
            spellCheck={false}
            autoCapitalize="none"
            autoCorrect="off"
            value={referenceText}
            onChange={(e) => onReferenceChange(e.target.value)}
          />
        </div>

        <details className="advanced-drawer">
          <summary>Advanced Parameters (Frame, Phred, Host)</summary>
          <div className="inline-grid">
            <div className="form-group">
              <label htmlFor="cds-start">CDS Start (1-based)</label>
              <input
                id="cds-start"
                type="number"
                min={1}
                value={cdsStart}
                onChange={(e) => onCdsStartChange(Math.max(1, Number(e.target.value) || 1))}
              />
            </div>
            <div className="form-group">
              <label htmlFor="min-phred">Min Phred Quality</label>
              <input
                id="min-phred"
                type="number"
                min={0}
                max={60}
                value={minPhred}
                onChange={(e) => onMinPhredChange(Math.max(0, Number(e.target.value) || 0))}
              />
            </div>
          </div>

          <div className="inline-grid">
            <div className="form-group" style={{ marginBlockEnd: 0 }}>
              <label htmlFor="genetic-code">Genetic Code</label>
              <select
                id="genetic-code"
                value={geneticCode}
                onChange={(e) => onGeneticCodeChange(Number(e.target.value))}
              >
                <option value={1}>Standard (NCBI 1)</option>
                <option value={2}>Vertebrate Mito (NCBI 2)</option>
              </select>
            </div>
            <div className="form-group" style={{ marginBlockEnd: 0 }}>
              <label htmlFor="host-org">Codon Host</label>
              <select
                id="host-org"
                value={host}
                onChange={(e) => onHostChange(e.target.value)}
              >
                <option value="human">Human</option>
                <option value="ecoli">E. coli</option>
              </select>
            </div>
          </div>
        </details>

        <fieldset className="mode-group">
          <legend>Repair &amp; Design Pipeline</legend>
          {MODE_LABELS.map((item) => {
            const inputId = `mode-${item.id}`;
            return (
              <div className="check-row" key={item.id}>
                <input
                  id={inputId}
                  type="checkbox"
                  checked={modes.includes(item.id)}
                  onChange={() => onToggleMode(item.id)}
                />
                <label htmlFor={inputId}>{item.label}</label>
              </div>
            );
          })}
        </fieldset>

        <div className="btn-row">
          <button type="submit" className="btn btn-primary" disabled={loading}>
            {loading ? "Running..." : "Analyze & Fix Variants"}
          </button>
          <button
            type="button"
            className="btn"
            disabled={loading}
            onClick={onAnalyzeOnly}
          >
            Scan Only
          </button>
        </div>
      </form>
    </section>
  );
}
