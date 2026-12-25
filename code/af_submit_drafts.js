/* ============================================================
   AlphaFold Server - submit all drafts automatically
   ------------------------------------------------------------
   HOW TO USE
     1. Go to https://alphafoldserver.com and upload your JSON
        (Upload JSON -> the jobs appear as drafts).
     2. Press F12 to open DevTools, click the "Console" tab.
     3. If the console warns about pasting, type:  allow pasting
        and press Enter.
     4. Paste this whole file, press Enter.
     5. Leave the tab open and in the foreground. Progress prints
        as it goes. It stops on its own when the drafts run out
        or the daily quota is hit.

   WHAT IT DOES
     Sets the list to 100 rows per page, then for each draft:
     opens it, clicks "Continue and preview job", clicks
     "Confirm and submit job". About 10 seconds per job.

   SETTINGS
     PREFIX  only drafts whose name starts with this are submitted.
             "B2_" = the benchmark jobs. Use "" for every draft.
     SKIP    names never to submit.
   ============================================================ */

const PREFIX = "B3_";
const SKIP = new Set(["M_10LG_L17D"]);

(async () => {
  const sleep = ms => new Promise(r => setTimeout(r, ms));

  const rows = () => [...document.querySelectorAll("tbody tr")]
    .map(r => ({ r, c: r.querySelectorAll("td") }))
    .filter(x => x.c.length > 2);

  const btn = label => [...document.querySelectorAll("button")]
    .find(b => String(b.innerText || "").trim().toLowerCase()
                 .includes(label.toLowerCase()) && !b.disabled);

  const quotaHit = () => /hit your daily quota/i.test(document.body.innerText || "");

  // --- show 100 rows per page so every draft is reachable -----
  try {
    const sel = [...document.querySelectorAll("mat-select")]
      .find(s => ["10", "25"].includes(String(s.innerText || "").trim()));
    if (sel) {
      (sel.querySelector("[role=combobox]") || sel).click();
      await sleep(800);
      const opt = [...document.querySelectorAll("mat-option")]
        .find(o => String(o.innerText || "").trim() === "100");
      if (opt) { opt.click(); await sleep(1500); }
    }
  } catch (e) {
    console.warn("could not set page size, continuing:", e.message);
  }

  const isDraft = x => x.c[1].innerText.includes("edit_document");
  const nameOf  = x => x.c[2].innerText.trim();

  const pending = rows().filter(isDraft)
                        .filter(x => nameOf(x).startsWith(PREFIX))
                        .filter(x => !SKIP.has(nameOf(x))).length;
  console.log(`%c${pending} draft(s) to submit`, "font-weight:bold");
  if (!pending) return console.log("nothing to do");

  const sent = [], failed = [];

  for (let i = 0; i < 200; i++) {
    if (quotaHit()) { console.warn("daily quota reached - stopping"); break; }

    const all = rows();
    // a name that already has a non-draft row has been submitted
    const done = new Set(all.filter(x => !isDraft(x)).map(nameOf));
    const next = all.find(x => isDraft(x)
                            && nameOf(x).startsWith(PREFIX)
                            && !done.has(nameOf(x))
                            && !SKIP.has(nameOf(x)));
    if (!next) { console.log("no drafts left"); break; }

    const name = nameOf(next);
    next.c[2].click();
    await sleep(3000);

    const cont = btn("Continue and preview job");
    if (!cont) {
      SKIP.add(name); failed.push([name, "no Continue button"]);
      console.warn(`skipped ${name}: no Continue button`);
      if (quotaHit()) { console.warn("daily quota reached - stopping"); break; }
      history.back(); await sleep(2500); continue;
    }
    cont.click();
    await sleep(3000);

    const confirm = btn("Confirm and submit job");
    if (!confirm) {
      SKIP.add(name); failed.push([name, "no Confirm button"]);
      console.warn(`skipped ${name}: no Confirm button`);
      history.back(); await sleep(2500); continue;
    }
    confirm.click();
    await sleep(3500);

    sent.push(name);
    console.log(`  [${sent.length}/${pending}] ${name}`);
    await sleep(500);
  }

  console.log(`%cdone - submitted ${sent.length}`, "font-weight:bold");
  if (failed.length) console.table(failed);
  const left = rows().filter(isDraft)
                     .filter(x => nameOf(x).startsWith(PREFIX))
                     .map(nameOf);
  if (left.length) console.log("still drafts:", left);
})();
