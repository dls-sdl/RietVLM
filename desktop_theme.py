"""White palette for the native desktop controls."""
from tkinter import ttk

WHITE = '#ffffff'
CANVAS = '#f5f7fa'
INK = '#19253a'
MUTED = '#4b5d73'
LINE = '#dce3ed'
ACCENT = '#2458be'
ACTIVE = '#194797'
TINT = '#ecf3ff'
FONT = 'Microsoft YaHei UI'


def install(root):
    root.configure(background=CANVAS)
    style = ttk.Style(root)
    style.theme_use('clam')
    style.configure('.', font=(FONT, 10), foreground=INK, background=WHITE,
                    bordercolor=LINE, lightcolor=LINE, darkcolor=LINE,
                    focuscolor=ACCENT, selectbackground=ACCENT, selectforeground=WHITE)
    style.configure('TFrame', background=WHITE)
    style.configure('Workspace.TFrame', background=CANVAS)
    style.configure('TLabel', background=WHITE, foreground=INK)
    style.configure('Muted.TLabel', foreground=MUTED)
    style.configure('Brand.TLabel', font=(FONT, 24, 'bold'))
    style.configure('Section.TLabel', font=(FONT, 11, 'bold'))
    style.configure('Metric.TLabel', font=(FONT, 20, 'bold'), foreground=ACCENT)
    style.configure('TSeparator', background=LINE)
    style.configure('TButton', background=WHITE, padding=(10, 7), borderwidth=1)
    style.map('TButton', background=[('disabled', CANVAS), ('pressed', TINT), ('active', TINT)],
              foreground=[('disabled', '#78869a')], bordercolor=[('focus', ACCENT)])
    style.configure('Primary.TButton', background=ACCENT, foreground=WHITE,
                    bordercolor=ACCENT, lightcolor=ACCENT, darkcolor=ACCENT,
                    focuscolor=WHITE, font=(FONT, 10, 'bold'), padding=(16, 8))
    style.map('Primary.TButton', background=[('disabled', CANVAS), ('pressed', ACTIVE), ('active', ACTIVE)],
              foreground=[('disabled', MUTED), ('!disabled', WHITE)],
              bordercolor=[('disabled', LINE), ('!disabled', ACCENT)])
    style.configure('Compact.TButton', padding=(6, 3))
    for name in ('TEntry', 'TCombobox', 'TSpinbox'):
        style.configure(name, padding=(6, 4), fieldbackground=WHITE, insertcolor=INK,
                        arrowcolor=MUTED, arrowsize=12)
        style.map(name, fieldbackground=[('readonly', WHITE), ('disabled', CANVAS)],
                  bordercolor=[('focus', ACCENT)], background=[('readonly', WHITE)])
    for name in ('TRadiobutton', 'TCheckbutton'):
        style.configure(name, indicatorbackground=WHITE, indicatormargin=(0, 2, 6, 2))
        style.map(name, indicatorbackground=[('selected', ACCENT), ('!selected', WHITE)],
                  background=[('active', TINT)])
    style.configure('TNotebook', background=WHITE, borderwidth=0, tabmargins=(0, 0, 0, 0))
    style.configure('TNotebook.Tab', background=WHITE, padding=(13, 8), foreground=MUTED,
                    bordercolor=WHITE, lightcolor=WHITE, darkcolor=WHITE)
    style.map('TNotebook.Tab', background=[('selected', TINT), ('active', CANVAS)],
              foreground=[('selected', ACCENT), ('active', INK)])
    style.configure('Treeview', background=WHITE, fieldbackground=WHITE, foreground=INK,
                    rowheight=32, borderwidth=0)
    style.configure('Treeview.Heading', background=CANVAS, foreground=MUTED,
                    font=(FONT, 10, 'bold'), padding=(8, 7), relief='flat')
    style.map('Treeview.Heading', background=[('active', TINT)])
    style.configure('Horizontal.TProgressbar', background=ACCENT, troughcolor=TINT,
                    lightcolor=ACCENT, darkcolor=ACCENT, bordercolor=TINT, thickness=4)
    style.configure('Vertical.TScrollbar', background=LINE, troughcolor=WHITE,
                    bordercolor=WHITE, lightcolor=LINE, darkcolor=LINE, arrowsize=10)
