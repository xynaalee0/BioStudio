import { useEffect, useRef, useState } from "react";
import { AlignmentViewer } from "./components/AlignmentViewer";
import { FixAuditPanel } from "./components/FixAuditPanel";
import { SequenceInputPanel } from "./components/SequenceInputPanel";
import { VariantTable } from "./components/VariantTable";
import type { AnalysisResponse, FixMode, PresetCase } from "./types";

type TabId = "variants" | "alignment" | "audit";
type SchemeSetting = "light" | "dark" | "system";

const STORAGE_KEY = "biostudio-color-scheme";

const TABS: { id: TabId; label: string }[] = [
  { id: "variants", label: "Variants & Errors" },
  { id: "alignment", label: "Sequence Alignment & Quality" },
  { id: "audit", label: "Fix Audit & Reports" },
];

function readStoredScheme(): SchemeSetting {
  try {
    const val = localStorage.getItem(STORAGE_KEY);
    if (val === "light" || val === "dark") return val;
  } catch {
    // Ignore storage access restrictions
  }
  return "system";
}

function getSystemDark(): boolean {
  return (
    typeof window !== "undefined" &&
    window.matchMedia("(prefers-color-scheme: dark)").matches
  );
}

function syncMetaColorScheme(setting: SchemeSetting) {
  const meta = document.querySelector('meta[name="color-scheme"]');
  if (meta) {
    meta.setAttribute("content", setting === "system" ? "light dark" : setting);
  }
}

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
  const [schemeSetting, setSchemeSetting] = useState<SchemeSetting>(readStoredScheme);
  const [systemDark, setSystemDark] = useState<boolean>(getSystemDark);
  const tabRefs = useRef<(HTMLButtonElement | null)[]>([]);

  const isDark =
    schemeSetting === "dark" || (schemeSetting === "system" && systemDark);

  useEffect(() => {
    syncMetaColorScheme(schemeSetting);
  }, [schemeSetting]);

  useEffect(() => {
    const mq = window.matchMedia("(prefers-color-scheme: dark)");
    const onSystemChange = (e: MediaQueryListEvent) => setSystemDark(e.matches);
    const onStorage = (e: StorageEvent) => {
      if (e.key === STORAGE_KEY) {
        setSchemeSetting(readStoredScheme());
      }
    };
    mq.addEventListener("change", onSystemChange);
    window.addEventListener("storage", onStorage);
    return () => {
      mq.removeEventListener("change", onSystemChange);
      window.removeEventListener("storage", onStorage);
    };
  }, []);

  const handleToggleColorScheme = () => {
    const target: "light" | "dark" = isDark ? "light" : "dark";
    const sys = getSystemDark();
    const matchesSystem = (target === "dark") === sys;
    const nextSetting: SchemeSetting = matchesSystem ? "system" : target;

    try {
      if (matchesSystem) {
        localStorage.removeItem(STORAGE_KEY);
      } else {
        localStorage.setItem(STORAGE_KEY, target);
      }
    } catch {
      // Theme still applies in DOM even if persistence is blocked
    }
    setSchemeSetting(nextSetting);
  };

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
          <div className="brand-lockup">
            <div className="brand-mark" aria-hidden="true">
              <svg width="24" height="24" viewBox="0 0 24 24" fill="none">
                <path
                  d="M7 4c4 3 6 13 10 16M17 4c-4 3-6 13-10 16M7 9h10M7 15h10"
                  stroke="currentColor"
                  strokeWidth="2.2"
                  strokeLinecap="round"
                />
              </svg>
            </div>
            <div>
              <h1>BioStudio</h1>
              <p className="subtitle">
                DNA Sequence QC, Variant Repair &amp; Mutation Reporting
              </p>
            </div>
          </div>

          <div className="header-actions">
            {result?.verification && (
              <span
                className={`badge ${result.verification.verified ? "badge-ok" : "sev-MODERATE"}`}
              >
                {result.verification.verified ? "Verified Repaired" : "Needs Review"}
              </span>
            )}
            <button
              type="button"
              className="theme-toggle"
              onClick={handleToggleColorScheme}
            >
              {isDark ? (
                <svg width="18" height="18" viewBox="0 0 24 24" fill="none" aria-hidden="true">
                  <circle cx="12" cy="12" r="4" stroke="currentColor" strokeWidth="2" />
                  <path
                    d="M12 2v2m0 16v2M4.93 4.93l1.41 1.41m11.32 11.32l1.41 1.41M2 12h2m16 0h2M4.93 19.07l1.41-1.41m11.32-11.32l1.41-1.41"
                    stroke="currentColor"
                    strokeWidth="2"
                    strokeLinecap="round"
                  />
                </svg>
              ) : (
                <svg width="18" height="18" viewBox="0 0 24 24" fill="none" aria-hidden="true">
                  <path
                    d="M21 12.79A9 9 0 1 1 11.21 3a7 7 0 0 0 9.79 9.79Z"
                    stroke="currentColor"
                    strokeWidth="2"
                    strokeLinecap="round"
                    strokeLinejoin="round"
                  />
                </svg>
              )}
              <span>{isDark ? "Light mode" : "Dark mode"}</span>
            </button>
          </div>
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
                  <div className="kpi-sub">Sample: {result.sample_id}</div>
                </div>
                <div className="kpi-card">
                  <div className="kpi-label">Ref Identity</div>
                  <div className="kpi-value">
                    {result.post_fix_alignment
                      ? `${result.post_fix_alignment.identity_percent}%`
                      : "N/A"}
                  </div>
                  <div className="kpi-sub">
                    Before fix:{" "}
                    {result.alignment ? `${result.alignment.identity_percent}%` : "N/A"}
                  </div>
                </div>
                <div className="kpi-card">
                  <div className="kpi-label">GC Content</div>
                  <div className="kpi-value">{result.quality_summary.gc_percent}%</div>
                  <div className="kpi-sub">QC Status: {result.quality_summary.qc_status}</div>
                </div>
                <div className="kpi-card">
                  <div className="kpi-label">Issues Resolved</div>
                  <div className="kpi-value">
                    {result.verification?.pre_fix_errors ?? result.errors.length} err &middot;{" "}
                    {result.variants.length} var
                  </div>
                  <div className="kpi-sub">
                    Remaining high-impact: {result.verification?.post_fix_high_severity ?? 0}
                  </div>
                </div>
              </div>

              {result.lollipop_svg && (
                <figure className="browser-frame" style={{ marginInline: 0, marginTop: 0 }}>
                  <div className="browser-chrome">
                    <span className="chrome-dots" aria-hidden="true">
                      <span className="chrome-dot" />
                      <span className="chrome-dot" />
                      <span className="chrome-dot" />
                    </span>
                    <span className="chrome-title">
                      Genomic / Transcript Mutation &amp; Error Map
                    </span>
                    <span className="hint">Hollow = reverted · Diamond = QC</span>
                  </div>
                  <div className="browser-body">
                    <div
                      className="svg-box"
                      dangerouslySetInnerHTML={{ __html: result.lollipop_svg }}
                    />
                  </div>
                  <figcaption className="visually-hidden">
                    Lollipop plot showing mutation and error positions along the sequence.
                  </figcaption>
                </figure>
              )}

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
