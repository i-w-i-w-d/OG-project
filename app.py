"""Графічний демонстратор лабораторної роботи АП4."""
import tkinter as tk
from tkinter import ttk, messagebox, filedialog
import csv
from matplotlib.figure import Figure
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from matplotlib.collections import LineCollection
from emst import solve
from benchmark import generate

TYPES={'Рівномірний':'uniform','Сітка':'grid','Пряма':'line','Парабола':'parabola','Кластери':'clusters','Майже пряма':'near_line','Коло (округлене)':'circle'}

class App:
    def __init__(self,root):
        self.root=root; root.title('АП4 — Евклідове мінімальне кістякове дерево'); root.geometry('1120x730')
        self.points=[]; self.result=None; self.limits=None
        self.n=tk.StringVar(value='100'); self.seed=tk.StringVar(value='23'); self.kind=tk.StringVar(value='Рівномірний'); self.mode=tk.StringVar(value='Автоматичний')
        self.show_dt=tk.BooleanVar(value=True); self.show_filtered=tk.BooleanVar(value=False); self.use_filter=tk.BooleanVar(value=True)
        self.status=tk.StringVar(value='Оберіть режим введення або згенеруйте точки.')
        root.columnconfigure(1,weight=1); root.rowconfigure(0,weight=1)
        pane=ttk.Frame(root,padding=12); pane.grid(row=0,column=0,sticky='ns')
        ttk.Label(pane,text='Завдання №23 (АП4)',font=('TkDefaultFont',12,'bold')).pack(anchor='w',pady=(0,10))
        ttk.Label(pane,text='Режим введення').pack(anchor='w'); ttk.Combobox(pane,textvariable=self.mode,values=['Ручний','Автоматичний'],state='readonly',width=23).pack(fill='x',pady=(0,8))
        for label,var in [('Кількість (1–10000)',self.n),('Початкове число генератора',self.seed)]:
            ttk.Label(pane,text=label).pack(anchor='w'); ttk.Entry(pane,textvariable=var).pack(fill='x',pady=(0,8))
        ttk.Label(pane,text='Конфігурація').pack(anchor='w'); ttk.Combobox(pane,textvariable=self.kind,values=list(TYPES),state='readonly',width=23).pack(fill='x',pady=(0,8))
        for label,cmd in [('Генерувати точки',self.generate),('Побудувати дерево',self.run),('Очистити',self.clear),('Експорт CSV',self.export),('Зберегти графік',self.save_plot)]:
            ttk.Button(pane,text=label,command=cmd).pack(fill='x',pady=3)
        ttk.Separator(pane).pack(fill='x',pady=8)
        ttk.Checkbutton(pane,text='Показати тріангуляцію',variable=self.show_dt,command=self.draw).pack(anchor='w')
        ttk.Checkbutton(pane,text='Показати кандидатів',variable=self.show_filtered,command=self.draw).pack(anchor='w')
        ttk.Checkbutton(pane,text='Фільтрувати перед Краскалом',variable=self.use_filter).pack(anchor='w')
        ttk.Label(pane,text='Ручний режим: клік на полі,\nне більше 100 точок.').pack(anchor='w',pady=12)
        self.fig=Figure(figsize=(7,6),dpi=100); self.ax=self.fig.add_subplot(111)
        self.canvas=FigureCanvasTkAgg(self.fig,master=root); self.canvas.get_tk_widget().grid(row=0,column=1,sticky='nsew')
        self.canvas.mpl_connect('button_press_event',self.click)
        ttk.Label(root,textvariable=self.status,padding=8,wraplength=1050).grid(row=1,column=0,columnspan=2,sticky='ew')
        self.draw()
    def generate(self):
        try:
            n=int(self.n.get()); seed=int(self.seed.get()); assert 1<=n<=10000
            self.points=generate(n,TYPES[self.kind.get()],seed); self.result=None; self.limits=None; self.mode.set('Автоматичний')
            self.status.set(f'Введено {len(self.points)} точок.'); self.draw()
        except (ValueError,AssertionError): messagebox.showerror('Помилка','Введіть цілу кількість 1–10000 та ціле початкове число.')
    def click(self,event):
        if self.mode.get()!='Ручний' or event.inaxes!=self.ax or event.button!=1: return
        if len(self.points)>=100: self.status.set('Ручний режим: максимум 100 точок. Очистіть поле.'); return
        self.limits=(self.ax.get_xlim(),self.ax.get_ylim())
        self.points.append((round(event.xdata),round(event.ydata))); self.result=None
        self.status.set(f'Введено {len(self.points)} точок.'); self.draw()
    def clear(self):
        self.points=[]; self.result=None; self.limits=None; self.status.set('Поле очищено.'); self.draw()
    def run(self):
        try:
            self.result=solve(self.points,self.use_filter.get()); r=self.result
            self.status.set(f'Введено: {len(self.points)} | Різних: {len(r.points)} | Ребер дерева: {len(r.tree)} | Делоне: {len(r.edges)} | Кандидатів: {len(r.candidates)} | Довжина: {r.length:.3f} | Час: {1000*r.seconds:.2f} мс')
            self.draw()
        except (ValueError,RuntimeError) as e: messagebox.showerror('Помилка',str(e))
    def draw(self):
        ax=self.ax; ax.clear(); ax.set_title('Множина точок та EMST'); ax.set_aspect('equal',adjustable='box'); ax.set_xlabel('x'); ax.set_ylabel('y')
        r=self.result; p=r.points if r is not None else self.points
        if p:
            if r is not None:
                if self.show_dt.get(): ax.add_collection(LineCollection([(p[a],p[b]) for a,b in r.edges],colors='#c4cbd2',linewidths=.45,label='Делоне'))
                if self.show_filtered.get(): ax.add_collection(LineCollection([(p[a],p[b]) for a,b in r.candidates],colors='#4a9b82',linewidths=.65,label='Кандидати'))
                ax.add_collection(LineCollection([(p[a],p[b]) for a,b,_ in r.tree],colors='#bb2635',linewidths=1.05,label='EMST'))
            x,y=zip(*p); ax.scatter(x,y,s=12 if len(p)<101 else 2,c='#172e45',zorder=4); ax.autoscale(); ax.margins(.07)
        else: ax.set_xlim(0,1000); ax.set_ylim(0,1000)
        if self.limits: ax.set_xlim(*self.limits[0]); ax.set_ylim(*self.limits[1])
        if r is not None and p and r.tree: ax.legend(loc='upper right',fontsize=8)
        self.fig.tight_layout(); self.canvas.draw_idle()
    def export(self):
        if self.result is None: return messagebox.showinfo('Експорт','Спочатку побудуйте дерево.')
        path=filedialog.asksaveasfilename(defaultextension='.csv',filetypes=[('CSV','*.csv')]);
        if not path: return
        with open(path,'w',newline='',encoding='utf-8-sig') as f:
            w=csv.writer(f); w.writerow(['x1','y1','x2','y2','distance_squared']); r=self.result
            for a,b,d in r.tree: w.writerow([*r.points[a],*r.points[b],d])
    def save_plot(self):
        path=filedialog.asksaveasfilename(defaultextension='.png',filetypes=[('PNG','*.png')]);
        if path: self.fig.savefig(path,dpi=200)

if __name__=='__main__':
    root=tk.Tk(); App(root); root.mainloop()
