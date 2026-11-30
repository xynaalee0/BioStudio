import { useEffect, useRef, useState } from "react";
import { AlignmentViewer } from "./components/AlignmentViewer";
import { FixAuditPanel } from "./components/FixAuditPanel";
import { SequenceInputPanel } from "./components/SequenceInputPanel";
import { VariantTable } from "./components/VariantTable";
import type { AnalysisResponse, FixMode, PresetCase } from "./types";

type TabId = "variants" | "alignment" | "audit";

const TABS: { id: TabId; label: string }[] = [
  { id: "variants", label: "Variants & QC Errors" },
  { id: "alignment", label: "Visual Alignment & Charts" },
  { id: "audit", label: "Fix Audit & Reports" },
];

export function App() {
  const [presets, setPresets] = useState<PresetCase[]>([]);
  const [activePresetId, setActivePresetId] = useState<string>("");
  const [sampleText, setSampleText] = useState<string>(
    ">Sample_Mutant\nATGGCTGAGTAGTGA"
  );
  const [referenceText, setReferenceText] = useState<string>(
    ">Reference_WT\nATGGCTGTGCAGTGA"
  );
  const [cdsStart, setCdsStart] = useState<number>(1);
  const [minPhred, setMinPhred] = useState<number>(20);
  const [geneticCode, setGeneticCode] = useState<number>(1);
  const [host, setHost] = useState<string>("human");
  const [modes, setModes] = useState<FixMode[]>([
    "qc_clean",
    "revert_variants",
    "crispr_design",
  ]);
  const [selectedVariantIds, setSelectedVariantIds] = useState<string[]>([]);
  const [result, setResult] = useState<AnalysisResponse | null>(null);
  const [loading, setLoading] = useState<boolean>(false);
  const [exporting, setExporting] = useState<string | null>(null);
  const [errorMsg, setErrorMsg] = useState<string>("");
  const [activeTab, setActiveTab] = useState<TabId>("variants");
  const tabRefs = useRef<(HTMLButtonElement | null)[]>([]);

  const executeEndpoint = async (
    endpoint: "/api/analyze" | "/api/fix",
    override?: {
      sampleText?: string;
      referenceText?: string;
      cdsStart?: number;
      modes?: FixMode[];
      variantIds?: string[];
    }
  ) => {
    setLoading(true);
    setErrorMsg("");
    const useModes = override?.modes ?? modes;
    const varIds = override?.variantIds ?? selectedVariantIds;
    try {
      const resp = await fetch(endpoint, {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify({
          sample_text: override?.sampleText ?? sampleText,
          reference_text: (override?.referenceText ?? referenceText) || null,
          cds_start: override?.cdsStart ?? cdsStart,
          min_phred: minPhred,
          genetic_code: geneticCode,
          host,
          modes: useModes,
          variant_ids: varIds.length > 0 ? varIds : null,
        }),
      });
      if (!resp.ok) {
        const errBody = await resp.json().catch(() => ({}));
        throw new Error(errBody.detail || `Request failed (${resp.status})`);
      }
      const data: AnalysisResponse = await resp.json();
      setResult(data);
    } catch (err) {
      setErrorMsg(err instanceof Error ? err.message : "Analysis failed.");
    } finally {
      setLoading(false);
    }
  };

  useEffect(() => {
    let active = true;
    fetch("/api/presets")
      .then((r) => r.json())
      .then((payload) => {
        if (!active || !payload?.cases?.length) return;
        setPresets(payload.cases);
        const first: PresetCase = payload.cases[0];
        setActivePresetId(first.id);
        setSampleText(first.sample);
        setReferenceText(first.reference);
        setCdsStart(first.cds_start);
        setModes(first.modes);
        void executeEndpoint("/api/fix", {
          sampleText: first.sample,
          referenceText: first.reference,
          cdsStart: first.cds_start,
          modes: first.modes,
          variantIds: [],
        });
      })
      .catch(() => {
        // Preset fetch is optional when offline
      });
    return () => {
      active = false;
    };
  }, []);

  const handleSelectPreset = (preset: PresetCase) => {
    setActivePresetId(preset.id);
    setSampleText(preset.sample);
    setReferenceText(preset.reference);
    setCdsStart(preset.cds_start);
    setModes(preset.modes);
    setSelectedVariantIds([]);
    void executeEndpoint("/api/fix", {
      sampleText: preset.sample,
      referenceText: preset.reference,
      cdsStart: preset.cds_start,
      modes: preset.modes,
      variantIds: [],
    });
  };

  const handleToggleMode = (mode: FixMode) => {
    setModes((prev) =>
      prev.includes(mode) ? prev.filter((m) => m !== mode) : [...prev, mode]
    );
  };

  const handleExport = async (
    fmt: "html" | "vcf" | "json" | "csv" | "fasta"
  ) => {
    setExporting(fmt);
    setErrorMsg("");
    try {
      const resp = await fetch("/api/report/export", {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify({
          sample_text: sampleText,
          reference_text: referenceText || null,
          cds_start: cdsStart,
          min_phred: minPhred,
          genetic_code: geneticCode,
          host,
          modes,
          variant_ids: selectedVariantIds.length > 0 ? selectedVariantIds : null,
          format: fmt,
        }),
      });
      if (!resp.ok) {
        const errBody = await resp.json().catch(() => ({}));
        throw new Error(errBody.detail || "Export failed.");
      }
      const blob = await resp.blob();
      const url = URL.createObjectURL(blob);
      const a = document.createElement("a");
      a.href = url;
      const ext = fmt === "fasta" ? "_fixed.fasta" : `.${fmt}`;
      a.download = `${result?.sample_id || "biotool"}${ext}`;
      document.body.append(a);
      a.click();
      a.remove();
      URL.revokeObjectURL(url);
    } catch (err) {
      setErrorMsg(err instanceof Error ? err.message : "Export failed.");
    } finally {
      setExporting(null);
    }
  };

  const handleTabKeyDown = (
    e: React.KeyboardEvent<HTMLButtonElement>,
    idx: number
  ) => {
    let nextIdx = idx;
    if (e.key === "ArrowRight") nextIdx = (idx + 1) % TABS.length;
    else if (e.key === "ArrowLeft") nextIdx = (idx - 1 + TABS.length) % TABS.length;
    else if (e.key === "Home") nextIdx = 0;
    else if (e.key === "End") nextIdx = TABS.length - 1;
    else return;
    e.preventDefault();
    setActiveTab(TABS[nextIdx].id);
    tabRefs.current[nextIdx]?.focus();
  };

  return (
    <div>
      <a href="#studio-main" className="skip-link visually-hidden">
        Skip to analysis workspace
      </a>

      <header className="app-header">
        <div className="header-inner">
          <div>
            <h1>BioTool — DNA Sequence Analysis &amp; Variant Repair Studio</h1>
            <p className="subtitle">
              Error detection, reference alignment, auditable variant repair &amp; mutation reporting
            </p>
          </div>
          {result?.verification && (
            <span
              className={`badge ${result.verification.verified ? "badge-ok" : "sev-MODERATE"}`}
            >
              {result.verification.verified ? "VERIFIED REPAIRED" : "NEEDS REVIEW"}
            </span>
          )}
        </div>
      </header>

      <main id="studio-main" className="studio-main" tabIndex={-1}>
        <SequenceInputPanel
          presets={presets}
          activePresetId={activePresetId}
          sampleText={sampleText}
          referenceText={referenceText}
          cdsStart={cdsStart}
          minPhred={minPhred}
          geneticCode={geneticCode}
          host={host}
          modes={modes}
          loading={loading}
          onSelectPreset={handleSelectPreset}
          onSampleChange={setSampleText}
          onReferenceChange={setReferenceText}
          onCdsStartChange={setCdsStart}
          onMinPhredChange={setMinPhred}
          onGeneticCodeChange={setGeneticCode}
          onHostChange={setHost}
          onToggleMode={handleToggleMode}
          onAnalyzeOnly={() => executeEndpoint("/api/analyze", { modes: [] })}
          onRunFix={() => executeEndpoint("/api/fix")}
        />

        <section className="card" aria-labelledby="results-heading">
          <h2 id="results-heading">Analysis &amp; Repair Workspace</h2>

          <div aria-live="polite">
            {errorMsg && (
              <div className="status-banner status-error" role="alert">
                {errorMsg}
              </div>
            )}
          </div>

          {!result ? (
            <p className="hint">
              Select a biological preset or paste your DNA sequence to detect errors, inspect
              variants, and apply verifiable fixes.
            </p>
          ) : (
            <div>
              <div className="kpi-grid">
                <div className="kpi-card">
                  <div className="kpi-label">Sequence Length</div>
                  <div className="kpi-value">
                    {result.original_sequence.length} &rarr; {result.fixed_sequence.length} bp
                  </div>
                </div>
                <div className="kpi-card">
                  <div className="kpi-label">GC Content</div>
                  <div className="kpi-value">{result.quality_summary.gc_percent}%</div>
                </div>
                <div className="kpi-card">
                  <div className="kpi-label">Ref Identity</div>
                  <div className="kpi-value">
                    {result.alignment ? `${result.alignment.identity_percent}%` : "N/A"} &rarr;{" "}
                    {result.post_fix_alignment
                      ? `${result.post_fix_alignment.identity_percent}%`
                      : "N/A"}
                  </div>
                </div>
                <div className="kpi-card">
                  <div className="kpi-label">Errors / Variants</div>
                  <div className="kpi-value">
                    {result.verification?.pre_fix_errors ?? result.errors.length} err /{" "}
                    {result.variants.length} var
                  </div>
                </div>
              </div>

              <div role="tablist" aria-label="Analysis views" className="tablist">
                {TABS.map((t, idx) => (
                  <button
                    key={t.id}
                    ref={(el) => {
                      tabRefs.current[idx] = el;
                    }}
                    id={`tab-${t.id}`}
                    type="button"
                    role="tab"
                    tabIndex={activeTab === t.id ? 0 : -1}
                    aria-selected={activeTab === t.id}
                    onKeyDown={(e) => handleTabKeyDown(e, idx)}
                    onClick={() => setActiveTab(t.id)}
                  >
                    {t.label}
                  </button>
                ))}
              </div>

              {TABS.map((t) => (
                <div
                  key={t.id}
                  role="tabpanel"
                  aria-labelledby={`tab-${t.id}`}
                  hidden={activeTab !== t.id}
                  tabIndex={activeTab === t.id ? 0 : undefined}
                >
                  {activeTab === t.id && (
                    <div className="panel-inner">
                      {t.id === "variants" && (
                        <VariantTable
                          variants={result.variants}
                          errors={result.errors}
                          selectedVariantIds={selectedVariantIds}
                          onToggleVariantId={(id) =>
                            setSelectedVariantIds((prev) =>
                              prev.includes(id)
                                ? prev.filter((x) => x !== id)
                                : [...prev, id]
                            )
                          }
                          onSelectAllVariants={() =>
                            setSelectedVariantIds(result.variants.map((v) => v.id))
                          }
                          onClearVariantSelection={() => setSelectedVariantIds([])}
                        />
                      )}
                      {t.id === "alignment" && <AlignmentViewer data={result} />}
                      {t.id === "audit" && (
                        <FixAuditPanel
                          data={result}
                          exporting={exporting}
                          onExport={handleExport}
                        />
                      )}
                    </div>
                  )}
                </div>
              ))}
            </div>
          )}
        </section>
      </main>
    </div>
  );
}

export default App;
