import { useEffect, useRef, useState } from "react";
import type { AnalysisResponse } from "../types";

interface AlignmentViewerProps {
  data: AnalysisResponse;
}

function legacyCopy(text: string): boolean {
  const prevFocus = document.activeElement as HTMLElement | null;
  const field = document.createElement("textarea");
  field.value = text;
  field.setAttribute("readonly", "");
  field.style.cssText = "position:fixed;inset-block-start:0;opacity:0";
  document.body.append(field);
  field.select();
  try {
    return document.execCommand("copy");
  } finally {
    field.remove();
    prevFocus?.focus({ preventScroll: true });
  }
}

export function AlignmentViewer({ data }: AlignmentViewerProps) {
  const [copyMsg, setCopyMsg] = useState<string>("");
  const lastMsgRef = useRef<string>("");
  const timerRef = useRef<number | undefined>(undefined);

  useEffect(() => {
    return () => {
      if (timerRef.current) window.clearTimeout(timerRef.current);
    };
  }, []);

  const handleCopyFixed = async () => {
    window.clearTimeout(timerRef.current);
    let msg = "Copied";
    try {
      await navigator.clipboard.writeText(data.fixed_sequence);
    } catch {
      if (!legacyCopy(data.fixed_sequence)) {
        msg = "Copy failed";
      }
    }
    if (msg === lastMsgRef.current) {
      msg = `${msg}\u00A0`;
    }
    lastMsgRef.current = msg;
    setCopyMsg(msg);
    timerRef.current = window.setTimeout(() => setCopyMsg(""), 2000);
  };

  const blocks: { start: number; ref: string; orig: string; fixed?: string; fixedRef?: string }[] = [];
  const blockSize = 60;
  if (data.alignment) {
    const r = data.alignment.aligned_ref;
    const q = data.alignment.aligned_query;
    const fq = data.post_fix_alignment?.aligned_query;
    const fr = data.post_fix_alignment?.aligned_ref;
    for (let s = 0; s < r.length; s += blockSize) {
      blocks.push({
        start: s,
        ref: r.slice(s, s + blockSize),
        orig: q.slice(s, s + blockSize),
        fixed: fq ? fq.slice(s, s + blockSize) : undefined,
        fixedRef: fr ? fr.slice(s, s + blockSize) : undefined,
      });
    }
  }

  return (
    <div>
      {data.lollipop_svg && (
        <figure style={{ margin: "0 0 1rem" }}>
          <div
            className="svg-box"
            dangerouslySetInnerHTML={{ __html: data.lollipop_svg }}
          />
          <figcaption className="hint" style={{ marginBlockStart: "0.35rem" }}>
            Genomic/transcript position map showing detected variants (filled = unfixed, hollow =
            reverted) and QC errors (diamonds).
          </figcaption>
        </figure>
      )}

      {data.phred_svg && (
        <figure style={{ margin: "0 0 1rem" }}>
          <div
            className="svg-box"
            dangerouslySetInnerHTML={{ __html: data.phred_svg }}
          />
          <figcaption className="hint" style={{ marginBlockStart: "0.35rem" }}>
            Phred base-call quality profile across read positions relative to threshold.
          </figcaption>
        </figure>
      )}

      <div className="copy-bar">
        <h3 style={{ margin: 0 }}>Repaired DNA Sequence ({data.fixed_sequence.length} bp)</h3>
        <span className="copy-wrap">
          <button
            type="button"
            className="btn"
            onClick={handleCopyFixed}
          >
            Copy Fixed DNA
          </button>
          <span className="copy-status" role="status">
            {copyMsg}
          </span>
        </span>
      </div>
      <pre className="seq-box seq-wrap" tabIndex={0} style={{ marginBlockEnd: "1rem" }}>
        {data.fixed_sequence}
      </pre>

      {blocks.length > 0 && (
        <div>
          <h3>Pairwise Alignment Diff (Ref vs Original vs Fixed)</h3>
          <pre className="seq-box" tabIndex={0}>
            {blocks.map((blk) => {
              const matchLine = Array.from(blk.ref)
                .map((rc, idx) => {
                  const qc = blk.orig[idx];
                  if (rc === qc && rc !== "-") return "|";
                  if (rc === "-" || qc === "-") return " ";
                  return "*";
                })
                .join("");

              return (
                <div key={blk.start} style={{ marginBlockEnd: "0.75rem" }}>
                  <div>{`Pos ${blk.start + 1}..${blk.start + blk.ref.length}`}</div>
                  <div>{`Ref  : ${blk.ref}`}</div>
                  <div>{`Match: ${matchLine}`}</div>
                  <div>
                    {"Orig : "}
                    {Array.from(blk.orig).map((qc, idx) =>
                      qc === blk.ref[idx] ? (
                        <span key={idx}>{qc}</span>
                      ) : (
                        <span key={idx} className="base-diff">
                          {qc}
                        </span>
                      )
                    )}
                  </div>
                  {blk.fixed && blk.fixedRef && (
                    <div>
                      {"Fixed: "}
                      {Array.from(blk.fixed).map((fqc, idx) =>
                        fqc === blk.fixedRef?.[idx] ? (
                          <span key={idx}>{fqc}</span>
                        ) : (
                          <span key={idx} className="base-fix">
                            {fqc}
                          </span>
                        )
                      )}
                    </div>
                  )}
                </div>
              );
            })}
          </pre>
        </div>
      )}
    </div>
  );
}
