"""The *Surface Science Spectra submission* dialog: choose the spectra, order
them, and write the filled Word template, the Excel figure workbook and the
data files (all the work is in ``sss``)."""

from __future__ import annotations

import os
import tkinter as tk
from tkinter import filedialog, messagebox, ttk

import sss
from workbook_ui import _finish

TITLE = "Surface Science Spectra submission"
TICK, BLANK = "☑", "☐"
COLUMNS = (("include", "Use", 44), ("figure", "Figure", 56),
           ("letter", "Acc.", 44), ("id", "Spectrum ID", 130),
           ("specimen", "Specimen", 190), ("region", "Spectrum", 110),
           ("publish", "Publish", 60))


class SssDialog(tk.Toplevel):
    def __init__(self, app, items, included):
        """``items`` are ``sss.Item``s in their default order; ``included``
        says which start ticked."""
        super().__init__(app.root)
        self.app = app
        self.title(TITLE)
        self.items = list(items)
        self.included = [bool(v) for v in included]
        saved = app.cfg.get("sss") or {}
        self.word_var = tk.StringVar(master=self, value=saved.get("word", ""))
        self.excel_var = tk.StringVar(master=self,
                                      value=saved.get("excel", ""))
        self.fits_var = tk.BooleanVar(master=self,
                                      value=saved.get("fits", True))
        self.data_var = tk.BooleanVar(master=self,
                                      value=saved.get("data", True))

        body = ttk.Frame(self, padding=10)
        body.pack(fill="both", expand=True)
        ttk.Label(body, text="Figures and Spectrum IDs are numbered in the "
                             "order shown. Click Use or Publish to change "
                             "them.").pack(anchor="w")
        mid = ttk.Frame(body)
        mid.pack(fill="both", expand=True, pady=(6, 6))
        self.tree = ttk.Treeview(mid, show="headings", selectmode="browse",
                                 columns=[c[0] for c in COLUMNS], height=12)
        for key, head, width in COLUMNS:
            self.tree.heading(key, text=head)
            self.tree.column(key, width=width, stretch=key == "specimen",
                             anchor="w" if key in ("id", "specimen",
                                                   "region") else "center")
        bar = ttk.Scrollbar(mid, orient="vertical", command=self.tree.yview)
        self.tree.configure(yscrollcommand=bar.set)
        self.tree.pack(side="left", fill="both", expand=True)
        bar.pack(side="left", fill="y")
        side = ttk.Frame(mid)
        side.pack(side="left", fill="y", padx=(8, 0))
        for text, command in (
                ("Move up", lambda: self._move_selected(-1)),
                ("Move down", lambda: self._move_selected(1)),
                ("Use all", lambda: self.set_all(True)),
                ("Use none", lambda: self.set_all(False))):
            ttk.Button(side, text=text, command=command).pack(fill="x",
                                                              pady=2)
        self.tree.bind("<Button-1>", self._click)

        grid = ttk.Frame(body)
        grid.pack(fill="x")
        grid.columnconfigure(1, weight=1)
        for row, (label, var, pattern) in enumerate((
                ("Word template", self.word_var, "*.docx"),
                ("Excel template", self.excel_var, "*.xlsx"))):
            ttk.Label(grid, text=label).grid(row=row, column=0, sticky="w",
                                             pady=2)
            ttk.Entry(grid, textvariable=var).grid(row=row, column=1,
                                                   sticky="ew", padx=6)
            ttk.Button(grid, text="Browse…",
                       command=lambda v=var, p=pattern: self._browse(v, p)
                       ).grid(row=row, column=2)
        ttk.Checkbutton(body, text="Show CasaXPS fits on the figures",
                        variable=self.fits_var).pack(anchor="w", pady=(6, 0))
        ttk.Checkbutton(body, text="Also write the measured data as "
                                   "two-column text files",
                        variable=self.data_var).pack(anchor="w")

        foot = ttk.Frame(body)
        foot.pack(fill="x", pady=(10, 0))
        ttk.Button(foot, text="Close", command=self.destroy).pack(side="right")
        ttk.Button(foot, text="Export…", command=self._export_clicked
                   ).pack(side="right", padx=6)
        self.status = ttk.Label(foot, text="")
        self.status.pack(side="left")
        self._refresh()
        _finish(self, app, 780, 520)

    # -- what the tests drive ---------------------------------------------
    def chosen(self):
        """The included items, numbered."""
        return sss.number([it for it, on in zip(self.items, self.included)
                           if on])

    def rows(self):
        self.chosen()
        out = []
        for it, on in zip(self.items, self.included):
            out.append({"include": on, "publish": it.publish,
                        "figure": it.figure if on else "",
                        "letter": it.letter if on else "",
                        "id": it.spectrum_id if on else "",
                        "specimen": it.region.sample,
                        "region": it.region.name})
        return out

    def toggle_include(self, k):
        self.included[k] = not self.included[k]
        self._refresh(k)

    def toggle_publish(self, k):
        self.items[k].publish = not self.items[k].publish
        self._refresh(k)

    def set_all(self, on):
        self.included = [on] * len(self.items)
        self._refresh()

    def move(self, k, step):
        j = k + step
        if not (0 <= j < len(self.items)):
            return k
        for seq in (self.items, self.included):
            seq[k], seq[j] = seq[j], seq[k]
        self._refresh(j)
        return j

    def set_templates(self, word, excel):
        self.word_var.set(word)
        self.excel_var.set(excel)

    def export(self, docx_path):
        """Write the submission beside ``docx_path``; returns the files."""
        items = self.chosen()
        word, excel = self.word_var.get().strip(), self.excel_var.get().strip()
        if not items:
            messagebox.showinfo(TITLE, "Tick at least one spectrum.",
                                parent=self)
            return []
        for path, what in ((word, "Word"), (excel, "Excel")):
            if not os.path.isfile(path):
                messagebox.showinfo(TITLE, f"Choose the {what} template "
                                           "first.", parent=self)
                return []
        stem = os.path.splitext(docx_path)[0]
        xlsx = stem + ".xlsx"
        fits = bool(self.fits_var.get())
        self.app.cfg["sss"] = {"word": word, "excel": excel, "fits": fits,
                               "data": bool(self.data_var.get())}
        self.app._write_settings()
        written = []
        try:
            self.configure(cursor="watch")
            self.update_idletasks()
            for out, tpl in ((docx_path, word), (xlsx, excel)):
                sss._not_the_template(tpl, out)
            sss.fill_word(word, docx_path, items,
                          statement=self.app.calibration_statement(),
                          fits=fits, all_regions=self.app._all_regions())
            written.append(docx_path)
            sss.fill_excel(excel, xlsx, items, fits=fits)
            written.append(xlsx)
            if self.data_var.get():
                written += sss.write_data_files(stem + "_data", items)
        except (sss.SssError, OSError) as exc:
            done = ("\n\nAlready written:\n" + "\n".join(written)
                    if written else "")
            messagebox.showerror(TITLE, f"{exc}{done}", parent=self)
            return written
        finally:
            self.configure(cursor="")
        self.status.configure(text=f"Wrote {len(written)} file(s).")
        return written

    # -- clicks ------------------------------------------------------------
    def _refresh(self, select=None):
        self.tree.delete(*self.tree.get_children())
        for k, row in enumerate(self.rows()):
            self.tree.insert("", "end", iid=str(k), values=[
                TICK if row["include"] else BLANK, row["figure"],
                row["letter"], row["id"], row["specimen"], row["region"],
                TICK if row["publish"] else BLANK])
        if select is not None:
            self.tree.selection_set(str(select))
            self.tree.see(str(select))

    def _click(self, event):
        row = self.tree.identify_row(event.y)
        if not row or self.tree.identify_region(event.x, event.y) != "cell":
            return
        col = self.tree.identify_column(event.x)
        keys = [c[0] for c in COLUMNS]
        key = keys[int(col.lstrip("#")) - 1]
        if key == "include":
            self.toggle_include(int(row))
            return "break"
        if key == "publish":
            self.toggle_publish(int(row))
            return "break"

    def _move_selected(self, step):
        sel = self.tree.selection()
        if sel:
            self.move(int(sel[0]), step)

    def _browse(self, var, pattern):
        path = filedialog.askopenfilename(
            parent=self, filetypes=[("Template", pattern)],
            initialdir=os.path.dirname(var.get()) or None)
        if path:
            var.set(path)

    def _export_clicked(self):
        path = filedialog.asksaveasfilename(
            parent=self, title="Save the submission (the workbook and data "
                               "files go beside it)",
            defaultextension=".docx", initialfile="SSS_submission.docx",
            filetypes=[("Word document", "*.docx")])
        if not path:
            return
        written = self.export(path)
        if written:
            messagebox.showinfo(
                TITLE, "Wrote:\n" + "\n".join(written) + "\n\nFields the "
                "files do not record still show the template's prompts: "
                "fill them in Word.", parent=self)
