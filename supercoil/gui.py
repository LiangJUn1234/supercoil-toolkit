"""
Graphical interface.

WHY THIS EXISTS
---------------
The people who will use this package are not necessarily the people who wrote it.
A biophysicist who wants to know where the buckling transition sits for a planned
experiment should not have to open a Python file, and should not be able to break
the model by editing one. This interface exposes exactly the quantities that
change between experiments and nothing else.

WHAT IS EXPOSED AND WHAT IS NOT
-------------------------------
Three fields are always editable: DNA length, force and salt concentration. These
are the properties of an experiment.

Two more, the bending and twist persistence lengths, are shown but locked. They
are properties of double-stranded DNA rather than of an experiment, and the
analysis in the fitting module depends on holding them fixed. Unlocking them
requires ticking a box, which is deliberate friction rather than an obstacle.

Everything else, the thermal energy, the helical repeat, the rise per base pair,
does not appear at all. There is no legitimate reason to change those from this
window, and offering them would only create a way to get wrong answers.

HOW ERRORS ARE HANDLED
----------------------
Three levels, matching the guard module. A value outside its physical range turns
the field red and refuses to compute, with a message naming the acceptable range.
A value inside the range but unusual computes normally and adds a note to a
warnings panel, because the result may still be what the user wants. A parameter
combination for which the model has no solution produces a dialog explaining
which physical condition failed, rather than a square root of a negative number.

The three tabs correspond to the three things anyone asks of this package:
predict a condition, fit a measured curve, and plan how many tethers to measure.
"""

import os
import sys
import traceback

import tkinter as tk
from tkinter import ttk, filedialog, messagebox

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import config
from supercoil import marko, fitting, design, io
from supercoil.guard import check_value, check_all, ParameterError, LIMITS, describe_limits

PAD = 8
OK_BG, BAD_BG = 'white', '#ffd9d9'


class NumericField(ttk.Frame):
    """A labelled entry that validates against guard.LIMITS as you type."""

    def __init__(self, parent, key, label, default, unit, locked=False):
        super().__init__(parent)
        self.key = key
        self.locked = locked
        ttk.Label(self, text=label, width=22, anchor='w').pack(side='left')
        self.var = tk.StringVar(value=str(default))
        self.entry = tk.Entry(self, textvariable=self.var, width=11,
                              state='disabled' if locked else 'normal')
        self.entry.pack(side='left')
        ttk.Label(self, text=unit, width=5, anchor='w').pack(side='left')
        lo, hi = LIMITS[key][0], LIMITS[key][1]
        ttk.Label(self, text=f'({lo:g} – {hi:g})', foreground='#777').pack(side='left')
        self.var.trace_add('write', lambda *_: self._recolor())

    def _recolor(self):
        try:
            check_value(self.key, self.var.get())
            self.entry.configure(background=OK_BG)
        except ParameterError:
            self.entry.configure(background=BAD_BG)

    def value(self):
        """Validated float. Raises ParameterError with a readable message."""
        check_value(self.key, self.var.get())
        return float(self.var.get())

    def set_locked(self, locked):
        self.entry.configure(state='disabled' if locked else 'normal')


class App(tk.Tk):
    def __init__(self):
        super().__init__()
        self.title('Supercoil Toolkit')
        self.geometry('820x680')
        self.minsize(760, 620)

        nb = ttk.Notebook(self)
        nb.pack(fill='both', expand=True, padx=PAD, pady=PAD)
        self.tab_predict = ttk.Frame(nb)
        self.tab_fit = ttk.Frame(nb)
        self.tab_design = ttk.Frame(nb)
        nb.add(self.tab_predict, text='  Predict  ')
        nb.add(self.tab_fit, text='  Fit a curve  ')
        nb.add(self.tab_design, text='  Plan an experiment  ')

        self._build_conditions()
        self._build_predict()
        self._build_fit()
        self._build_design()
        self.calculate()

    # ---- shared condition panel ----
    def _build_conditions(self):
        box = ttk.LabelFrame(self.tab_predict, text='Experiment conditions')
        box.pack(fill='x', padx=PAD, pady=PAD)
        self.f_len = NumericField(box, 'DNA_LENGTH_BP', 'DNA length',
                                  config.DNA_LENGTH_BP, 'bp')
        self.f_force = NumericField(box, 'FORCE_PN', 'Applied force',
                                    config.FORCE_PN, 'pN')
        self.f_salt = NumericField(box, 'SALT_MM', 'Monovalent salt',
                                   config.SALT_MM, 'mM')
        for w in (self.f_len, self.f_force, self.f_salt):
            w.pack(fill='x', padx=PAD, pady=2)

        adv = ttk.LabelFrame(self.tab_predict,
                             text='DNA elastic constants (locked: properties of DNA, '
                                  'not of your experiment)')
        adv.pack(fill='x', padx=PAD, pady=(0, PAD))
        self.f_A = NumericField(adv, 'A_NM', 'Bending length A', config.A_NM, 'nm',
                                locked=True)
        self.f_C = NumericField(adv, 'C_NM', 'Twist length C', config.C_NM, 'nm',
                                locked=True)
        for w in (self.f_A, self.f_C):
            w.pack(fill='x', padx=PAD, pady=2)
        self.unlock = tk.BooleanVar(value=False)
        ttk.Checkbutton(adv, text='Unlock (only if you know why you are changing these)',
                        variable=self.unlock, command=self._toggle_lock
                        ).pack(anchor='w', padx=PAD, pady=(2, 6))

    def _toggle_lock(self):
        for w in (self.f_A, self.f_C):
            w.set_locked(not self.unlock.get())

    def _conditions(self):
        return dict(n_bp=self.f_len.value(), f=self.f_force.value(),
                    salt=self.f_salt.value(), A=self.f_A.value(), C=self.f_C.value())

    # ---- tab 1 ----
    def _build_predict(self):
        ttk.Button(self.tab_predict, text='Calculate', command=self.calculate
                   ).pack(pady=(0, PAD))
        self.out = tk.Text(self.tab_predict, height=13, wrap='word',
                           font=('Courier New', 10), relief='solid', borderwidth=1)
        self.out.pack(fill='both', expand=True, padx=PAD)
        self.warn = tk.Text(self.tab_predict, height=6, wrap='word',
                            background='#fffbe6', foreground='#5c4400',
                            relief='solid', borderwidth=1)
        self.warn.pack(fill='x', padx=PAD, pady=PAD)

    def calculate(self):
        try:
            c = self._conditions()
        except ParameterError as e:
            messagebox.showerror('Value out of range', str(e))
            return
        config.DNA_LENGTH_BP = c['n_bp']
        config.FORCE_PN = c['f']
        config.SALT_MM = c['salt']
        config.A_NM = c['A']
        config.C_NM = c['C']
        try:
            P = float(marko.P_of_salt(c['salt']))
            kw = dict(A=c['A'], C=c['C'], P=P, f=c['f'], n_bp=c['n_bp'])
            ss, sp = marko.dLk_s(**kw), marko.dLk_p(**kw)
            tq = marko.torque_coexist(A=c['A'], C=c['C'], P=P, f=c['f'])
            lk = marko.lk0(c['n_bp'])
        except ParameterError as e:
            messagebox.showerror('No solution for these parameters', str(e))
            return
        except Exception:
            messagebox.showerror('Unexpected error', traceback.format_exc())
            return

        txt = (f'{"DNA length":<28}{c["n_bp"]:>12.0f} bp\n'
               f'{"Force":<28}{c["f"]:>12.3f} pN\n'
               f'{"Monovalent salt":<28}{c["salt"]:>12.1f} mM\n'
               f'{"":-<44}\n'
               f'{"P (from salt)":<28}{P:>12.2f} nm\n'
               f'{"Relaxed linking number Lk0":<28}{lk:>12.2f} turns\n'
               f'{"":-<44}\n'
               f'{"Buckling transition":<28}{ss:>12.2f} turns\n'
               f'{"Coexistence ends at":<28}{sp:>12.2f} turns\n'
               f'{"Torque in coexistence":<28}{tq:>12.3f} pN nm'
               f'   ({tq / config.KT_PN_NM:.2f} kT)\n'
               f'\nBetween those two turn numbers the molecule is part extended and\n'
               f'part plectonemic, and the torque stays at the value above.\n')
        self.out.delete('1.0', 'end')
        self.out.insert('1.0', txt)

        ws = check_all(DNA_LENGTH_BP=c['n_bp'], FORCE_PN=c['f'], SALT_MM=c['salt'],
                       A_NM=c['A'], C_NM=c['C'])
        self.warn.delete('1.0', 'end')
        self.warn.insert('1.0', ('\n\n'.join('!  ' + w for w in ws)
                                 if ws else 'No warnings. All values are in their usual ranges.'))

    # ---- tab 2 ----
    def _build_fit(self):
        top = ttk.Frame(self.tab_fit)
        top.pack(fill='x', padx=PAD, pady=PAD)
        ttk.Button(top, text='Open hat curve file...', command=self.do_fit).pack(side='left')
        ttk.Label(top, text='   Excel or text export; conditions are taken from the Predict tab',
                  foreground='#777').pack(side='left')
        self.fit_out = tk.Text(self.tab_fit, wrap='word', font=('Courier New', 10),
                               relief='solid', borderwidth=1)
        self.fit_out.pack(fill='both', expand=True, padx=PAD, pady=(0, PAD))

    def do_fit(self):
        path = filedialog.askopenfilename(
            title='Select a hat curve file',
            filetypes=[('Data files', '*.xlsx *.xls *.txt *.csv'), ('All files', '*.*')])
        if not path:
            return
        try:
            c = self._conditions()
        except ParameterError as e:
            messagebox.showerror('Value out of range', str(e))
            return
        self.fit_out.delete('1.0', 'end')
        self.fit_out.insert('end', os.path.basename(path) + '\n' + '=' * 68 + '\n')
        try:
            curves = io.read_hat_curve(path)
        except ImportError:
            messagebox.showerror(
                'Missing package',
                'Reading Excel files needs the openpyxl package.\n\n'
                'Install it with:\n    pip install openpyxl\n\n'
                'Text and CSV exports work without it.')
            return
        except Exception as e:
            messagebox.showerror('Could not read the file',
                                 f'{e}\n\nExpected paired columns such as\n'
                                 f'"turns - green" and "Z postion - green".')
            return
        if not curves:
            self.fit_out.insert('end', 'No recognisable tether columns found.\n')
            return
        for label, turns, z in curves:
            usable, why = io.quality_check(turns, z)
            if not usable:
                self.fit_out.insert('end', f'\n[{label}]  skipped: {why}\n')
                continue
            g = fitting.fit_global(turns, z, A=c['A'], C=c['C'], f=c['f'], n_bp=c['n_bp'])
            if not g['success']:
                self.fit_out.insert('end', f'\n[{label}]  fit failed: {g["message"]}\n')
                continue
            s = fitting.fit_segmented(turns, z)
            self.fit_out.insert(
                'end',
                f'\n[{label}]  {len(turns)} points, peak at {g["t0"]:.1f} turns, '
                f'residual {g["rms"]:.3f} um\n'
                f'    P                  {g["P"]:8.2f} nm\n'
                f'    Buckling           {g["dLk_s"]:8.2f} turns\n'
                f'    Coexistence ends   {g["dLk_p"]:8.2f} turns\n'
                f'    Torque             {g["torque"]:8.3f} pN nm\n')
            if s['success']:
                self.fit_out.insert(
                    'end',
                    f'    (local intersection method would give '
                    f'{s["dLk_s"]:.2f} turns; that method is biased low)\n')

    # ---- tab 3 ----
    def _build_design(self):
        top = ttk.Frame(self.tab_design)
        top.pack(fill='x', padx=PAD, pady=PAD)
        ttk.Label(top, text='Salt concentrations to compare (mM, comma separated)').pack(side='left')
        self.salts = tk.StringVar(value='10, 50, 100, 200')
        tk.Entry(top, textvariable=self.salts, width=26).pack(side='left', padx=6)
        ttk.Button(top, text='Compute', command=self.do_design).pack(side='left')
        self.design_out = tk.Text(self.tab_design, wrap='none', font=('Courier New', 10),
                                  relief='solid', borderwidth=1)
        self.design_out.pack(fill='both', expand=True, padx=PAD, pady=(0, PAD))

    def do_design(self):
        try:
            c = self._conditions()
            salts = [float(s) for s in self.salts.get().replace(';', ',').split(',') if s.strip()]
            if len(salts) < 2:
                raise ValueError('Give at least two concentrations.')
            for s in salts:
                check_value('SALT_MM', s)
        except (ParameterError, ValueError) as e:
            messagebox.showerror('Check the input', str(e))
            return
        config.DNA_LENGTH_BP = c['n_bp']
        config.FORCE_PN = c['f']
        config.A_NM, config.C_NM = c['A'], c['C']
        self.design_out.delete('1.0', 'end')
        self.design_out.insert('end',
                               f'DNA {c["n_bp"]:.0f} bp at {c["f"]:.2f} pN\n\n'
                               f'{"salt":>8}{"P":>9}{"buckling":>11}{"coex end":>11}\n')
        for s in salts:
            r = design.predict(s, c['f'], c['n_bp'])
            self.design_out.insert('end', f'{s:>8.0f}{r["P_nm"]:>9.2f}'
                                          f'{r["dLk_s"]:>11.2f}{r["dLk_p"]:>11.2f}\n')
        self.design_out.insert(
            'end', f'\n\nTethers needed per condition\n'
                   f'{"compare":>14}{"shift":>9}{"unpaired":>11}{"paired":>9}\n')
        for i, a in enumerate(salts):
            for b in salts[i + 1:]:
                d = abs(design.predict(a, c['f'], c['n_bp'])['dLk_s']
                        - design.predict(b, c['f'], c['n_bp'])['dLk_s'])
                nu = design.n_required(a, b, c['f'], c['n_bp'], paired=False)
                npd = design.n_required(a, b, c['f'], c['n_bp'], paired=True)
                self.design_out.insert('end', f'{f"{a:.0f} vs {b:.0f}":>14}{d:>9.2f}'
                                              f'{nu:>11.0f}{npd:>9.0f}\n')
        self.design_out.insert(
            'end',
            '\n"Paired" means measuring both salt concentrations on the same tether,\n'
            'exchanging buffer in between. That cancels tether-to-tether variation\n'
            'and is the only way to reduce the numbers above substantially: changing\n'
            'force or DNA length leaves the unpaired column essentially unchanged.\n')


def main():
    App().mainloop()


if __name__ == '__main__':
    main()
