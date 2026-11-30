import { useEffect, useRef, useState } from "react";
import type { AnalysisResponse } from "../types";

interface AlignmentViewerProps {
  data: AnalysisResponse;
}

function projectThreeWayAlignment(
  preRef: string,
  preQ: string,
  postRef: string,
  postQ: string
): { ref: string; orig: string; fixed: string } {
  const outRef: string[] = [];
  const outOrig: string[] = [];
  const outFixed: string[] = [];
  let iPre = 0;
  let iPost = 0;

  while (iPre < preRef.length || iPost < postRef.length) {
    if (iPost < postRef.length && postRef[iPost] === "-") {
      outRef.push("-");
      outOrig.push("-");
      outFixed.push(postQ[iPost]);
      iPost += 1;
    } else if (iPre < preRef.length && preRef[iPre] === "-") {
      outRef.push("-");
      outOrig.push(preQ[iPre]);
      outFixed.push("-");
      iPre += 1;
    } else if (iPre < preRef.length && iPost < postRef.length) {
      outRef.push(preRef[iPre]);
      outOrig.push(preQ[iPre]);
      outFixed.push(postQ[iPost]);
      iPre += 1;
      iPost += 1;
    } else if (iPre < preRef.length) {
      outRef.push(preRef[iPre]);
      outOrig.push(preQ[iPre]);
      outFixed.push("-");
      iPre += 1;
    } else {
      outRef.push(postRef[iPost]);
      outOrig.push("-");
      outFixed.push(postQ[iPost]);
      iPost += 1;
    }
  }
  return { ref: outRef.join(""), orig: outOrig.join(""), fixed: outFixed.join("") };
}

function renderDiffSegments(
  line: string,
  refLine: string,
  diffClass: string,
  blockOffset: number,
  trackName: string
) {
  const segments: { start: number; text: string; isDiff: boolean }[] = [];
  for (let pos = 0; pos < line.length; pos += 1) {
    const isDiff = line[pos] !== refLine[pos];
    const last = segments[segments.length - 1];
    if (last && last.isDiff === isDiff) {
      last.text += line[pos];
    } else {
      segments.push({ start: pos, text: line[pos], isDiff });
    }
  }
  return segments.map((seg) => {
    const segKey = `${trackName}-${blockOffset + seg.start}`;
    return seg.isDiff ? (
      <span key={segKey} className={diffClass}>
        {seg.text}
      </span>
    ) : (
      <span key={segKey}>{seg.text}</span>
    );
  });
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
      if (!navigator.clipboard?.writeText) {
        throw new Error("Clipboard unavailable");
      }
      await navigator.clipboard.writeText(data.fixed_sequence);
    } catch {
      msg = "Copy failed";
    }
    if (msg === lastMsgRef.current) {
      msg = `${msg}\u00A0`;
    }
    lastMsgRef.current = msg;
    setCopyMsg(msg);
    timerRef.current = window.setTimeout(() => setCopyMsg(""), 2000);
  };

  const blocks: { start: number; ref: string; orig: string; fixed?: string }[] = [];
  const blockSize = 60;
  if (data.alignment) {
    const hasChanges = data.fixed_sequence !== data.original_sequence;
    const projected =
      hasChanges && data.post_fix_alignment
        ? projectThreeWayAlignment(
            data.alignment.aligned_ref,
            data.alignment.aligned_query,
            data.post_fix_alignment.aligned_ref,
            data.post_fix_alignment.aligned_query
          )
        : {
            ref: data.alignment.aligned_ref,
            orig: data.alignment.aligned_query,
            fixed: undefined,
          };

    for (let s = 0; s < projected.ref.length; s += blockSize) {
      blocks.push({
        start: s,
        ref: projected.ref.slice(s, s + blockSize),
        orig: projected.orig.slice(s, s + blockSize),
        fixed: projected.fixed ? projected.fixed.slice(s, s + blockSize) : undefined,
      });
    }
  }

  return (
    <div>
      {data.phred_svg && (
        <figure style={{ margin: "0 0 1.15rem" }}>
          <div
            className="svg-box"
            dangerouslySetInnerHTML={{ __html: data.phred_svg }}
          />
          <figcaption className="hint" style={{ marginBlockStart: "0.4rem" }}>
            Phred base-call quality profile across read positions relative to Q threshold.
          </figcaption>
        </figure>
      )}

      <div className="copy-bar">
        <h3 id="repaired-seq-heading" style={{ margin: 0 }}>
          Repaired DNA Sequence ({data.fixed_sequence.length} bp)
        </h3>
        <span className="copy-wrap">
          <button type="button" className="btn" onClick={handleCopyFixed}>
            Copy Fixed DNA
          </button>
          <span className="copy-status" role="status">
            {copyMsg}
          </span>
        </span>
      </div>
      <div
        tabIndex={0}
        role="region"
        aria-labelledby="repaired-seq-heading"
        style={{ marginBlockEnd: "1.1rem" }}
      >
        <pre className="seq-box seq-wrap">{data.fixed_sequence}</pre>
      </div>

      {blocks.length > 0 && (
        <div>
          <h3 id="pairwise-diff-heading">
            Pairwise Alignment Diff (Ref vs Original vs Fixed)
          </h3>
          <div tabIndex={0} role="region" aria-labelledby="pairwise-diff-heading">
            <pre className="seq-box">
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
                      {renderDiffSegments(
                        blk.orig,
                        blk.ref,
                        "base-diff",
                        blk.start,
                        "orig"
                      )}
                    </div>
                    {blk.fixed && (
                      <div>
                        {"Fixed: "}
                        {renderDiffSegments(
                          blk.fixed,
                          blk.ref,
                          "base-fix",
                          blk.start,
                          "fixed"
                        )}
                      </div>
                    )}
                  </div>
                );
              })}
            </pre>
          </div>
        </div>
      )}
    </div>
  );
}
