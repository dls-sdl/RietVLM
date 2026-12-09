"""Native Windows/Tk desktop UI. No web server, no saved API credentials."""
import json,math,os,subprocess,sys,threading,queue,shutil,uuid
from datetime import datetime
from pathlib import Path
import tkinter as tk
from tkinter import ttk,filedialog,messagebox,simpledialog
from app_info import APP_NAME, APP_TITLE, VERSION
from diffraction_input import XRD_SUFFIXES, input_snapshot
from desktop_theme import CANVAS, INK, LINE, WHITE, install
from instrument_presets import list_presets,profile_directory,save_preset,sha256
from phase_inputs import MAX_PHASES
from result_assessment import assessment
from vlm_client import chat_endpoint

ROOT=Path(__file__).resolve().parent
if (ROOT/'_embedded_html').is_dir():
    sys.path.insert(0,str(ROOT/'_embedded_html'))
REPORT_FILES=('report.html','summary.html','final_parameters.csv','final_parameters.json')

def section_heading(parent,text):
    ttk.Separator(parent).pack(fill='x',pady=(12,9))
    ttk.Label(parent,text=text,style='Section.TLabel').pack(anchor='w',pady=(0,4))

def structure_summary(state):
    labels={'coordinates':'原子坐标','thermal':'温度参数（共享 Uiso）'}
    lines=['结构参数自动门控（'+('适度宽松' if state.get('tolerant_mode') else '严格/旧运行')+'）：']
    gates=state.get('structure_gates',[])
    for group,label in labels.items():
        records=[g for g in gates if g['group']==group]
        if not records:
            lines.append(label+'：尚未评估 / 本次配置未启用');continue
        g=records[-1]
        if group in state.get('completed',[]):outcome='试探后保留，需复核' if 'anchor_'+group in state.get('exploratory_structure_stages',[]) else '精修后已保留'
        elif group in state.get('failed_groups',[]):outcome='尝试后未通过，已回退'
        else:outcome='允许尝试，候选尚未接受' if g.get('opened') else '未开放'
        opinion={'accept':'接受','pause':'暂停','rollback':'回退'}.get(g.get('visual_gate'),'未知')
        lines.append(label+'：'+outcome+'；VLM建议'+opinion+'；来源='+str(g.get('source')))
        readiness={'ready':'可开放','trial_only':'仅限可回退试探','not_ready':'暂不开放','unclear':'未明确'}.get(g.get('structure_readiness'))
        if readiness:lines.append('  结构参数许可：'+readiness+'（与整体质量接受分开）')
        errors=g.get('physical_and_prerequisite_errors',[])
        lines.append('  前置检查：'+('；'.join(errors) if errors else '通过'))
        if g.get('warnings'):lines.append('  提示：'+'；'.join(g['warnings']))
        lines.append('  视觉理由：'+g.get('visual_reason','详见专家意见页与决策日志'))
    if state.get('coordinate_retry_fixed_atoms'):lines.append('坐标重试策略涉及的氢原子 '+', '.join(v['phase']+'/'+v['atom'] for v in state['coordinate_retry_fixed_atoms']))
    if state.get('skipped_groups'):lines.append('跳过的组：'+', '.join(state['skipped_groups']))
    if state.get('extension_groups'):lines.append('旧流程扩展记录：'+json.dumps(state['extension_groups'],ensure_ascii=False))
    repair=state.get('residual_repair')
    if repair:
        lines.append('残差修正：'+repair.get('status','未知'))
        for trial in repair.get('trials',[]):
            lines.append('  '+trial['kind']+'：'+('保留' if trial['accepted'] else '回退')+'；Rwp '+str(trial['before_rwp'])+' → '+str(trial.get('after_rwp','不可用'))+'；'+'；'.join(trial.get('errors',[])))
        if repair.get('review_reason'):lines.append('  修正后视觉意见：'+repair['review_reason'])
    return '\n'.join(lines)


class App:
    def __init__(self,root):
        self.root=root;self.events=queue.Queue();self.process=None;self.folder=None;self.running=False;self.photo=None
        self.preview_image=None
        self.preview_resize=None
        self.image_mtime=None
        self.mass_rows=()
        root.title(APP_TITLE)
        root.geometry('1280x880')
        root.minsize(1040,700)
        root.protocol('WM_DELETE_WINDOW',self.close)
        install(root)
        header=ttk.Frame(root,padding=(22,12));header.pack(fill='x')
        ttk.Label(header,text=APP_TITLE,style='Brand.TLabel').pack(side='left')
        ttk.Label(header,text=f'单谱 Rietveld 精修 · 1–{MAX_PHASES} 相',style='Muted.TLabel').pack(side='right')
        ttk.Separator(root).pack(fill='x')
        body=ttk.Frame(root,style='Workspace.TFrame')
        body.pack(fill='both',expand=True,padx=16,pady=14)
        body.columnconfigure(0,minsize=380)
        body.columnconfigure(1,weight=1)
        body.rowconfigure(0,weight=1)
        sidebar=tk.Frame(body,background=WHITE,highlightthickness=1,highlightbackground=LINE)
        sidebar.grid(row=0,column=0,sticky='nsew',padx=(0,12))
        results=tk.Frame(body,background=WHITE,highlightthickness=1,highlightbackground=LINE)
        results.grid(row=0,column=1,sticky='nsew')
        right=ttk.Frame(results,padding=(16,12));right.pack(fill='both',expand=True)
        left_container=ttk.Frame(sidebar)
        footer=ttk.Frame(sidebar,padding=(14,10));footer.pack(side='bottom',fill='x')
        ttk.Separator(sidebar).pack(side='bottom',fill='x')
        left_container.pack(fill='both',expand=True)
        canvas=tk.Canvas(left_container,width=350,background=WHITE,highlightthickness=0)
        scroll=ttk.Scrollbar(left_container,orient='vertical',command=canvas.yview)
        canvas.configure(yscrollcommand=scroll.set);scroll.pack(side='right',fill='y');canvas.pack(side='left',fill='both',expand=True)
        left=ttk.Frame(canvas,padding=(14,10));window=canvas.create_window((0,0),window=left,anchor='nw')
        left.bind('<Configure>',lambda e:canvas.configure(scrollregion=canvas.bbox('all')));canvas.bind('<Configure>',lambda e:canvas.itemconfigure(window,width=e.width))
        def scroll_sidebar(event):
            widget=event.widget
            while widget is not None and widget is not left_container:
                widget=getattr(widget,'master',None)
            if widget is left_container and event.delta:
                canvas.yview_scroll(-max(1,abs(event.delta)//120) if event.delta>0 else max(1,abs(event.delta)//120),'units')
                return 'break'
        root.bind('<MouseWheel>',scroll_sidebar,add='+')
        self.paths={}
        ttk.Label(left,text='样品输入',style='Section.TLabel').pack(anchor='w')
        self.file_input(left,'衍射谱数据','input.xy',[('衍射谱',' '.join('*'+suffix for suffix in XRD_SUFFIXES))])
        scan_row=ttk.Frame(left)
        scan_row.pack(fill='x',pady=(6,0))
        self.scan_number=tk.StringVar()
        ttk.Label(scan_row,text='扫描序号（多扫描文件）',style='Muted.TLabel').pack(side='left')
        ttk.Entry(scan_row,textvariable=self.scan_number,width=5).pack(side='left',padx=(6,0))
        phase_section=ttk.Frame(left);phase_section.pack(fill='x',pady=(10,4))
        row=ttk.Frame(phase_section);row.pack(fill='x')
        self.phase_count=tk.StringVar()
        ttk.Label(row,textvariable=self.phase_count).pack(side='left')
        self.add_phase_button=ttk.Button(row,text='添加 CIF',command=self.choose_cifs)
        self.add_phase_button.pack(side='right')
        self.phase_rows=ttk.Frame(phase_section);self.phase_rows.pack(fill='x',pady=(4,0))
        self.phase_rows.columnconfigure(1,weight=1)
        self.phase_inputs=[]
        self.render_phases()
        section_heading(left,'仪器配置')
        self.file_input(left,'仪器文件（可选）','instrument.instprm',[('GSAS-II','*.instprm')])
        ttk.Label(left,text='仪器预设').pack(anchor='w',pady=(7,2))
        row=ttk.Frame(left);row.pack(fill='x')
        self.preset_choice=ttk.Combobox(row,state='readonly',width=26)
        self.preset_choice.pack(side='left',fill='x',expand=True)
        ttk.Button(row,text='保存预设',command=self.import_preset).pack(side='right')
        self.preset_directory=profile_directory()
        self.active_instrument=tk.StringVar()
        ttk.Label(left,textvariable=self.active_instrument,wraplength=310,style='Muted.TLabel').pack(anchor='w',pady=(6,0))
        self.preset_choice.bind('<<ComboboxSelected>>',self.update_instrument_hint)
        self.paths['instrument.instprm'].trace_add('write',self.update_instrument_hint)
        self.load_presets()
        self.cycles=tk.IntVar(value=20);self.repeats=tk.IntVar(value=8)
        section_heading(left,'精修设置')
        self.refinement_mode=tk.StringVar(value='quantitative')
        row=ttk.Frame(left);row.pack(fill='x')
        for value,label in [('quantitative','日常定量'),('advanced','高级结构精修')]:
            ttk.Radiobutton(row,text=label,value=value,variable=self.refinement_mode).pack(side='left',padx=(0,8))
        self.mode_hint=tk.StringVar()
        ttk.Label(left,textvariable=self.mode_hint,wraplength=310,style='Muted.TLabel').pack(anchor='w',pady=(4,7))
        row=ttk.Frame(left);row.pack(fill='x')
        for label,var,low,high in [('Max cycles',self.cycles,1,100),('每组调用上限',self.repeats,3,30)]:
            box=ttk.Frame(row);box.pack(side='left',padx=4);ttk.Label(box,text=label).pack();ttk.Spinbox(box,textvariable=var,from_=low,to=high,width=10).pack()
        self.tolerant_mode=tk.BooleanVar(value=True)
        self.repair_enabled=tk.BooleanVar(value=True)
        self.try_lorentzian=tk.BooleanVar(value=True);self.allow_coordinates=tk.BooleanVar(value=True);self.allow_thermal=tk.BooleanVar(value=True)
        ttk.Checkbutton(left,text='自动诊断与修正残差（局部峰 / 峰位 / 峰形）',variable=self.repair_enabled).pack(anchor='w')
        ttk.Checkbutton(left,text='自动测试 Lorentzian X/Y',variable=self.try_lorentzian).pack(anchor='w',pady=(8,0))
        self.structure_options=ttk.Frame(left)
        ttk.Checkbutton(self.structure_options,text='通过门控后试修原子坐标',variable=self.allow_coordinates).pack(anchor='w')
        ttk.Checkbutton(self.structure_options,text='坐标复审通过后试修共享 Uiso',variable=self.allow_thermal).pack(anchor='w')
        ttk.Checkbutton(self.structure_options,text='允许有限的结构试探，结果保留复核标记',variable=self.tolerant_mode).pack(anchor='w')
        self.review_controls=ttk.Frame(left);self.review_controls.pack(fill='x',pady=(10,8))
        self.final_visual_review=tk.BooleanVar(value=False)
        self.vlm_enhanced_review=tk.BooleanVar(value=False)
        ttk.Checkbutton(self.review_controls,text='VLM 增强审查与复试',variable=self.vlm_enhanced_review).pack(anchor='w')
        ttk.Checkbutton(self.review_controls,text='启用 VLM 最终审图',variable=self.final_visual_review).pack(anchor='w')
        self.review_credentials=ttk.Frame(self.review_controls)
        self.vlm_endpoint=tk.StringVar(value=os.environ.get('RIETVLM_BASE_URL',''))
        ttk.Label(self.review_credentials,text='VLM 服务地址').pack(anchor='w',pady=(6,3))
        ttk.Entry(self.review_credentials,textvariable=self.vlm_endpoint).pack(fill='x')
        ttk.Label(self.review_credentials,text='API Key（如服务需要，仅当前运行）').pack(anchor='w',pady=(6,3));self.key=tk.StringVar()
        ttk.Entry(self.review_credentials,textvariable=self.key,show='●').pack(fill='x')
        self.model=tk.StringVar(value=os.environ.get('RIETVLM_MODEL',''))
        ttk.Label(self.review_credentials,text='视觉模型 ID').pack(anchor='w',pady=(8,3))
        ttk.Entry(self.review_credentials,textvariable=self.model).pack(fill='x')
        ttk.Label(self.review_credentials,text='填写支持图像的 OpenAI 兼容接口。启用后会向配置的服务发送去除数值刻度的图。',wraplength=310,style='Muted.TLabel').pack(anchor='w',pady=(4,0))
        self.refinement_mode.trace_add('write',self.update_mode)
        self.final_visual_review.trace_add('write',self.update_mode)
        self.vlm_enhanced_review.trace_add('write',self.update_mode)
        self.update_mode()
        self.output=tk.StringVar(value=str(ROOT/'results'))
        section_heading(left,'保存设置')
        ttk.Label(left,text='结果保存目录').pack(anchor='w',pady=(0,4));row=ttk.Frame(left);row.pack(fill='x')
        ttk.Entry(row,textvariable=self.output).pack(side='left',fill='x',expand=True);ttk.Button(row,text='选择',command=self.pick_output).pack(side='right')
        ttk.Button(left,text='导出已有结果的报告与参数',command=self.export_existing).pack(fill='x',pady=(8,0))
        self.start_button=ttk.Button(footer,text='开始精修',command=self.start,style='Primary.TButton')
        self.start_button.pack(side='left',fill='x',expand=True,padx=(0,8))
        self.stop_button=ttk.Button(footer,text='停止',command=self.stop,state='disabled')
        self.stop_button.pack(side='right')
        self.state=tk.StringVar(value='等待导入 XRD 与 CIF')
        status_label=ttk.Label(right,textvariable=self.state,style='Section.TLabel',wraplength=560)
        status_label.pack(fill='x',pady=(0,6))
        status_label.bind('<Configure>',lambda event: event.widget.configure(wraplength=max(150,event.width-4)))
        self.bar=ttk.Progressbar(right,mode='indeterminate')
        self.summary=ttk.Frame(right);self.summary.pack(fill='x',pady=(4,0))
        summary=self.summary
        metric=ttk.Frame(summary);metric.pack(side='left',anchor='n',padx=(0,20))
        ttk.Label(metric,text='保留模型 Rwp',style='Muted.TLabel').pack(anchor='w')
        self.metrics=tk.StringVar(value='—')
        ttk.Label(metric,textvariable=self.metrics,style='Metric.TLabel').pack(anchor='w')
        checks=ttk.Frame(summary);checks.pack(side='left',fill='x',expand=True,pady=1)
        self.quality_status=tk.StringVar()
        self.mass_status=tk.StringVar(value='精修结果生成后显示各相质量分数')
        self.review_details=tk.StringVar()
        self.run_instrument=tk.StringVar()
        self.candidate_metric=tk.StringVar()
        for variable in (self.quality_status,self.run_instrument,self.candidate_metric,self.review_details):
            label=ttk.Label(checks,textvariable=variable,wraplength=500,style='Muted.TLabel')
            label.bind('<Configure>',lambda event: event.widget.configure(wraplength=max(150,event.width-8)))
            def show_status(*args, label=label, variable=variable):
                if variable.get():
                    label.pack(fill='x',pady=(0,3))
                else:
                    label.pack_forget()
            variable.trace_add('write',show_status)
        ttk.Separator(right).pack(fill='x',pady=(10,0))
        gatebox=ttk.LabelFrame(right,text='操作者门控：只有你的确认才能接受候选',padding=8);gatebox.pack_forget()
        self.gate_request=None;self.gate_text=tk.StringVar(value='等待生成证据图');self.reviewed=tk.BooleanVar(value=False);self.model_reliable=tk.BooleanVar(value=False)
        ttk.Label(gatebox,textvariable=self.gate_text,wraplength=700).pack(fill='x')
        ttk.Checkbutton(gatebox,text='我已审阅本次证据图和检查结果',variable=self.reviewed).pack(anchor='w')
        ttk.Checkbutton(gatebox,text='申请坐标/热参数时：我确认物相模型可靠，可测试本组',variable=self.model_reliable).pack(anchor='w')
        self.background_shape=tk.StringVar(value='采用 VLM 判断')
        ttk.Combobox(gatebox,textvariable=self.background_shape,values=['采用 VLM 判断','平整：6–12阶','非平整：13–20阶'],state='readonly').pack(anchor='w')
        self.gate_note=tk.StringVar();ttk.Entry(gatebox,textvariable=self.gate_note).pack(fill='x',pady=3)
        buttons=ttk.Frame(gatebox);buttons.pack(fill='x');self.gate_buttons={}
        for action,label in [('accept','接受 / 继续'),('rollback','回退 / 不接受'),('pause','暂停等待')]:
            button=ttk.Button(buttons,text=label,command=lambda a=action:self.respond_gate(a),state='disabled');button.pack(side='left',padx=2);self.gate_buttons[action]=button
        ttk.Button(buttons,text='打开本次证据图',command=self.open_evidence).pack(side='left',padx=2)
        result_actions=ttk.Frame(right)
        result_actions.pack(side='bottom',fill='x')
        tabs=ttk.Notebook(right);tabs.pack(fill='both',expand=True)
        self.tabs=tabs
        plotframe=ttk.Frame(tabs,padding=(0,10,0,0))
        tabs.add(plotframe,text='拟合与差谱')
        self.zoom_button=ttk.Button(plotframe,text='缩放并查看差谱',command=self.open_plot,state='disabled',style='Compact.TButton')
        self.zoom_button.pack(anchor='e',padx=2,pady=(0,4))
        self.preview=ttk.Frame(plotframe)
        self.preview.pack(fill='both',expand=True)
        self.plotlabel=ttk.Label(self.preview,text='精修开始后显示拟合曲线',anchor='center',style='Muted.TLabel')
        self.plotlabel.place(relx=.5,rely=.5,anchor='center')
        self.preview.bind('<Configure>',self.queue_preview)
        composition=ttk.Frame(tabs,padding=(0,10,0,0))
        tabs.add(composition,text='物相含量')
        ttk.Label(composition,textvariable=self.mass_status,style='Muted.TLabel',wraplength=560).pack(anchor='w',pady=(0,8))
        self.mass_table=ttk.Treeview(composition,columns=('phase','cif','mass','esd'),show='headings',height=8)
        for key,label,width,stretch in (
            ('phase','物相',55,False),('cif','CIF 文件',200,True),
            ('mass','质量分数',100,False),('esd','标准不确定度',126,False),
        ):
            self.mass_table.heading(key,text=label,anchor='w')
            self.mass_table.column(key,width=width,minwidth=width,stretch=stretch,anchor='w')
        self.mass_table.tag_configure('alternate',background=CANVAS)
        self.mass_table.pack(fill='both',expand=True)
        self.html_tab=ttk.Frame(tabs,padding=(0,8,0,0))
        tabs.add(self.html_tab,text='结果报告')
        self.html_message=ttk.Label(self.html_tab,text='精修结束后显示 HTML 结果报告',style='Muted.TLabel')
        self.html_message.pack(anchor='w',padx=10,pady=8)
        self.html_frame=None
        self.logs={}
        self.log_text={}
        self.log_stamp=None
        self.log_offset=0
        for name,title in [('history','收敛记录'),('expert','专家意见'),('log','计算日志')]:
            frame=ttk.Frame(tabs,padding=(0,8,0,0));tabs.add(frame,text=title)
            widget=tk.Text(frame,wrap='word',font=('Consolas',10),state='disabled',background=WHITE,
                           foreground=INK,padx=10,pady=8,borderwidth=0,highlightthickness=1,highlightbackground=LINE)
            scroll=ttk.Scrollbar(frame,command=widget.yview);widget.configure(yscrollcommand=scroll.set);scroll.pack(side='right',fill='y');widget.pack(fill='both',expand=True);self.logs[name]=widget
        ttk.Separator(result_actions).pack(fill='x',pady=(8,8))
        row=ttk.Frame(result_actions);row.pack(fill='x')
        for title,file in [('浏览器打开报告','report.html'),('结果目录',None)]:
            ttk.Button(row,text=title,command=lambda f=file:self.open_result(f)).pack(side='left',padx=(0,6))
        self.result_path=tk.StringVar()
        path_label=ttk.Label(result_actions,textvariable=self.result_path,style='Muted.TLabel')
        path_label.pack(fill='x',pady=(6,0))
        path_label.bind('<Configure>',lambda event: event.widget.configure(wraplength=max(150,event.width-4)))
        root.after(800,self.poll)

    def file_input(self,parent,label,name,types):
        ttk.Label(parent,text=label).pack(anchor='w',pady=(7,2))
        row=ttk.Frame(parent);row.pack(fill='x')
        var=tk.StringVar();self.paths[name]=var
        ttk.Entry(row,textvariable=var,width=32).pack(side='left',fill='x',expand=True)
        ttk.Button(row,text='选择',command=lambda:self.pick(var,types)).pack(side='right')
    def pick(self,var,types):
        path=filedialog.askopenfilename(filetypes=types+[('所有文件','*.*')]);
        if path:var.set(path)
    def choose_cifs(self):
        files=filedialog.askopenfilenames(title='选择已知物相的 CIF（支持多选）',parent=self.root,
                                          filetypes=[('CIF','*.cif')])
        try:
            self.add_cifs(files)
        except (OSError,ValueError) as exc:
            messagebox.showerror('无法添加 CIF',str(exc),parent=self.root)
    def add_cifs(self,files):
        existing={path for path,_ in self.phase_inputs}
        unique=dict.fromkeys(Path(file).resolve() for file in files)
        new_files=[path for path in unique if path not in existing]
        for path in new_files:
            if not path.is_file() or path.suffix.lower()!='.cif':
                raise ValueError('请选择有效的 CIF 文件：'+str(path))
        if len(self.phase_inputs)+len(new_files)>MAX_PHASES:
            raise ValueError(f'最多可添加 {MAX_PHASES} 个物相 CIF')
        self.phase_inputs.extend((path,tk.StringVar()) for path in new_files)
        self.render_phases()
    def remove_cif(self,index):
        self.phase_inputs.pop(index)
        self.render_phases()
    def render_phases(self):
        for widget in self.phase_rows.winfo_children():
            widget.destroy()
        count=len(self.phase_inputs)
        self.phase_count.set(f'物相 CIF（{count}/{MAX_PHASES}）')
        self.add_phase_button.configure(state='disabled' if count==MAX_PHASES else 'normal')
        if not count:return
        ttk.Label(self.phase_rows,text='CIF 文件').grid(row=0,column=1,sticky='w')
        ttk.Label(self.phase_rows,text='标称比（可选）').grid(row=0,column=2,padx=4)
        for index,(path,nominal) in enumerate(self.phase_inputs,1):
            ttk.Label(self.phase_rows,text=str(index)).grid(row=index,column=0,padx=(0,5))
            filename=ttk.Entry(self.phase_rows,width=18)
            filename.insert(0,path.name)
            filename.configure(state='readonly')
            filename.grid(row=index,column=1,sticky='ew')
            ttk.Entry(self.phase_rows,textvariable=nominal,width=7).grid(row=index,column=2,padx=4)
            ttk.Button(self.phase_rows,text='移除',width=4,style='Compact.TButton',command=lambda i=index-1:self.remove_cif(i)).grid(row=index,column=3,pady=1)
    def load_presets(self,selected=None):
        presets=list_presets(self.preset_directory)
        self.presets=sorted(presets.values(),key=lambda preset: (preset['name'].casefold(),preset['id']))
        labels=['自动波长与默认峰形']
        for index,preset in enumerate(self.presets,1):
            label=f"{index}. {preset['name']}"
            if preset.get('conditions'):label+=' · '+preset['conditions']
            labels.append(label)
        self.preset_choice.configure(values=labels)
        current=next((index for index,preset in enumerate(self.presets,1) if preset['id']==selected),0)
        self.preset_choice.current(current)
        self.update_instrument_hint()
    def selected_preset(self):
        index=self.preset_choice.current()
        return self.presets[index-1] if index>0 else None
    def update_instrument_hint(self,*args):
        manual=self.paths['instrument.instprm'].get().strip()
        preset=self.selected_preset()
        if manual:
            text='将在本次使用：'+Path(manual).name
        elif preset:
            text='将在本次使用：'+preset['name']
            if preset.get('conditions'):text+=' · '+preset['conditions']
        else:
            text='自动使用可识别的谱图波长和默认峰形。缺少波长时使用默认 Cu Kα。'
        self.active_instrument.set(text)
    def import_preset(self):
        initial=self.paths['instrument.instprm'].get().strip()
        path=filedialog.askopenfilename(parent=self.root,title='选择要保存的 GSAS-II 仪器文件',
                  initialdir=str(Path(initial).parent) if initial else None,filetypes=[('GSAS-II','*.instprm')])
        if not path:return
        name=simpledialog.askstring('仪器预设','输入预设名称，可写仪器型号',initialvalue=Path(path).stem,parent=self.root)
        if name is None:return
        conditions=simpledialog.askstring('仪器预设','输入扫描条件或校准记录（可留空）',parent=self.root)
        if conditions is None:return
        try:
            selected=save_preset(self.preset_directory,path,name,conditions)
            self.paths['instrument.instprm'].set('')
            self.load_presets(selected)
        except (OSError,ValueError) as exc:
            messagebox.showerror('无法保存仪器预设',str(exc),parent=self.root)
    def update_mode(self,*args):
        advanced=self.refinement_mode.get()=='advanced'
        if advanced:
            self.structure_options.pack(fill='x',before=self.review_controls)
            self.mode_hint.set('坐标和共享 Uiso 按组检查；密钥缺失或审查未通过时保持初值。')
        else:
            self.structure_options.pack_forget()
            self.mode_hint.set('固定原子坐标、温度参数和占位率，精修比例因子与谱形。')
        if advanced or self.final_visual_review.get() or self.vlm_enhanced_review.get():
            self.review_credentials.pack(fill='x')
        else:
            self.review_credentials.pack_forget()
    def pick_output(self):
        path=filedialog.askdirectory()
        if path:self.output.set(path)
    def write(self,name,text,*,append=False):
        previous=self.log_text.get(name,'')
        if (append and not text) or (not append and text==previous):return
        widget=self.logs[name]
        anchor=widget.index('@0,0')
        widget.configure(state='normal')
        if append:
            widget.insert('end-1c',text)
            text=previous+text
        elif text.startswith(previous):
            widget.insert('end-1c',text[len(previous):])
        else:
            widget.delete('1.0','end')
            widget.insert('1.0',text)
        widget.configure(state='disabled')
        widget.yview(anchor)
        self.log_text[name]=text

    def show_html_report(self):
        path=self.folder/'summary.html'
        if not path.is_file():return
        try:
            if self.html_frame is None:
                from tkinterweb import HtmlFrame

                self.html_frame=HtmlFrame(self.html_tab,messages_enabled=False,javascript_enabled=False,
                                          forms_enabled=False,objects_enabled=False,threading_enabled=False,
                                          width=1,height=1,on_link_click=lambda url:None)
            self.html_frame.load_url(path.resolve().as_uri(),force=True)
            self.html_message.pack_forget()
            self.html_frame.pack(fill='both',expand=True)
            if self.tabs.index('current')==0:
                self.tabs.select(self.html_tab)
        except (ImportError,OSError,RuntimeError,tk.TclError):
            self.html_message.configure(text='HTML 预览组件不可用。可点击「浏览器打开报告」。')
            self.html_message.pack(anchor='w',padx=10,pady=8)

    def start(self):
        if self.running:return
        try:
            c,r=self.cycles.get(),self.repeats.get()
            if not 1<=c<=100 or not 3<=r<=30:raise ValueError('Max cycles 需为1–100，每组调用上限需为3–30')
            paths={k:Path(v.get().strip()) for k,v in self.paths.items() if v.get().strip()}
            if 'input.xy' not in paths:raise ValueError('请选择 XRD 数据')
            if not 1<=len(self.phase_inputs)<=MAX_PHASES:raise ValueError(f'请选择 1–{MAX_PHASES} 个物相 CIF')
            phase_paths=[path for path,_ in self.phase_inputs]
            paths.update({f'phase{i}.cif':path for i,path in enumerate(phase_paths,1)})
            for p in paths.values():
                if not p.is_file():raise ValueError('输入文件不存在：'+str(p))
            instrument='instrument.instprm'
            preset=self.selected_preset()
            profile={'kind':'automatic'}
            if instrument in paths:
                if paths[instrument].suffix.lower()!='.instprm':raise ValueError('请选择 GSAS-II .instprm 文件')
                profile={'kind':'file','source_file':paths[instrument].name}
            elif preset:
                paths[instrument]=self.preset_directory/preset['id']/instrument
                if not paths[instrument].is_file():raise ValueError('找不到所选预设的仪器文件，请重新保存预设')
                profile={**preset,'kind':'preset'}
            xrd=paths.pop('input.xy')
            paths[input_snapshot(xrd)]=xrd
            scan_text=self.scan_number.get().strip()
            if scan_text and (not scan_text.isdecimal() or int(scan_text)<1):
                raise ValueError('扫描序号须为正整数，单条谱可留空')
            entries=[var.get().strip() for _,var in self.phase_inputs]
            nominal=None
            if any(entries):
                try:
                    ratio=[float(value) for value in entries]
                except ValueError as exc:
                    raise ValueError('请为每个已选物相填写数值比例，或将比例全部留空') from exc
                if not all(math.isfinite(x) and x>=0 for x in ratio) or max(ratio)<=0:raise ValueError('标称质量比须为非负有限数，且至少一项大于零')
                scaled=[value/max(ratio) for value in ratio]
                nominal=[value/sum(scaled) for value in scaled]
            mode=self.refinement_mode.get();advanced=mode=='advanced'
            review=self.final_visual_review.get()
            enhanced=self.vlm_enhanced_review.get()
            enabled=advanced or review or enhanced
            address=self.vlm_endpoint.get().strip() if enabled else ''
            model=self.model.get().strip() if enabled else ''
            if (review or enhanced or address or model) and (not address or not model):
                raise ValueError('请同时填写 VLM 服务地址和视觉模型 ID')
            endpoint=chat_endpoint(address) if address else ''
            key=(self.key.get().strip() or os.environ.get('RIETVLM_API_KEY','')) if endpoint else ''
            config={'software_name':APP_NAME,'software_version':VERSION,'automatic':True,'nominal_mass_fractions':nominal,'cycles':c,'repeats':r,'model':model,'vlm_endpoint':endpoint,'workflow':'single_anchor_auto_v3',
                'refinement_mode':mode,'final_visual_review':review,'vlm_enhanced_review':enhanced,'instrument_profile':profile,
                'tolerant_mode':self.tolerant_mode.get() if advanced else False,'residual_repair':self.repair_enabled.get(),'repair_passes':1,'try_lorentzian':self.try_lorentzian.get(),'allow_coordinates':advanced and self.allow_coordinates.get(),'allow_thermal':advanced and self.allow_thermal.get(),
                'inputs':{k:str(v) for k,v in paths.items()},'scan_number':int(scan_text) if scan_text else None,
                'phase_mapping':{f'Phase_{i}':path.stem for i,path in enumerate(phase_paths,1)}}
            base=Path(self.output.get().strip()).expanduser().resolve();base.mkdir(parents=True,exist_ok=True)
            folder=base/(datetime.now().strftime('%Y%m%d_%H%M%S')+'_'+uuid.uuid4().hex[:6]);folder.mkdir()
            for name,p in paths.items():shutil.copyfile(p,folder/name)
            if instrument in paths and profile['kind']=='file':profile['sha256']=sha256(folder/instrument)
            (folder/'config.json').write_text(json.dumps(config,ensure_ascii=False,indent=2),encoding='utf-8')
            self.folder=folder
            payload={'config':config,'key':key};self.key.set('')
            self.launch([str(ROOT/'job.py'),str(self.folder)],json.dumps(payload).encode('utf-8'));payload.clear()
        except Exception as e:messagebox.showerror('无法开始',str(e))
    def launch(self,args,data=b'',*,export_only=False):
        self.running=True;self.start_button.configure(state='disabled');self.stop_button.configure(state='disabled' if export_only else 'normal')
        self.bar.pack(fill='x',pady=(0,6),before=self.summary)
        self.bar.start(12)
        self.state.set('正在生成报告和参数表…' if export_only else '正在启动 GSAS-II…')
        folder=self.folder
        self.result_path.set('当前结果目录：'+str(folder))
        self.phase_mapping={}
        try:
            self.phase_mapping=json.loads((folder/'config.json').read_text(encoding='utf-8')).get('phase_mapping',{})
        except (OSError,ValueError):
            pass
        self.metrics.set('—')
        self.log_stamp=None
        self.log_offset=0
        for name in self.logs:self.write(name,'')
        if self.html_frame is not None:self.html_frame.pack_forget()
        self.html_message.configure(text='精修结束后显示 HTML 结果报告')
        self.html_message.pack(anchor='w',padx=10,pady=8)
        self.tabs.select(0)
        for variable in (self.quality_status,self.run_instrument,self.candidate_metric,self.review_details):variable.set('')
        self.show_composition('',{})
        self.preview_image=None
        self.photo=None
        self.plotlabel.configure(image='',text='精修开始后显示拟合曲线')
        self.zoom_button.configure(state='disabled')
        self.image_mtime=None
        self.export_only=export_only
        self.worker_log=folder/('report_export.log' if export_only else 'desktop_worker.log')
        log_path=self.worker_log
        def work():
            python=Path(os.environ.get('GSASII_PYTHON') or sys.executable)
            console_python=python.with_name('python.exe')
            if python.name.casefold()=='pythonw.exe' and console_python.is_file():
                python=console_python
            prefix=python.parent
            env=dict(os.environ,PYTHONIOENCODING='utf-8');env['PATH']=os.pathsep.join([str(prefix),str(prefix/'Library'/'bin'),str(prefix/'Scripts'),env.get('PATH','')])
            try:
                with log_path.open('w',encoding='utf-8') as log:
                    self.process=subprocess.Popen([str(python),'-u',*args],stdin=subprocess.PIPE,stdout=log,stderr=log,env=env,cwd=str(ROOT),creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0))
                    # An operator gate may wait indefinitely. Waiting time must
                    # not count as an automatic timeout or imply consent.
                    self.process.communicate(data)
                    if self.process.returncode:
                        raise RuntimeError(f'任务退出异常。日志文件：\n{log_path}')
                missing=[name for name in REPORT_FILES if not (folder/name).is_file()]
                if missing:
                    raise RuntimeError(f'输出文件缺失：{", ".join(missing)}\n结果目录：{folder}')
                self.events.put(('done',None))
            except Exception as e:self.events.put(('error',str(e)))
        threading.Thread(target=work,daemon=True).start()
    def stop(self):
        if self.folder and self.running:
            (self.folder/'cancel.flag').touch();self.state.set('已请求停止；当前调用结束后回退未完成参数组并输出报告');self.stop_button.configure(state='disabled')
    def export_existing(self):
        if self.running:return
        initial=self.folder if self.folder and self.folder.is_dir() else ROOT/'results'
        path=filedialog.askdirectory(title='选择某一次精修的结果子目录',initialdir=str(initial))
        if not path:return
        folder=Path(path)
        if not (folder/'status.json').is_file() or not any((folder/name).is_file() for name in ('accepted.gpx','imported.gpx')):
            messagebox.showerror('请选择单次运行目录','该目录须包含 status.json 和 accepted.gpx 或 imported.gpx。')
            return
        self.folder=folder
        self.launch([str(ROOT/'export_existing.py'),str(folder)],export_only=True)
    def poll(self):
        if self.folder:
            try:
                d=json.loads((self.folder/'status.json').read_text(encoding='utf-8'))
                gate=d.get('gate')
                if gate and (not self.gate_request or gate['id']!=self.gate_request['id']):
                    self.background_shape.set('采用 VLM 判断');self.gate_request=gate;self.reviewed.set(False);self.model_reliable.set(False);self.gate_note.set('')
                    proposal=gate['proposal']
                    label={'raw_screen':'阶段一：原始谱筛查','final_review':'阶段五：单谱终检','anchor_background':'背景组','anchor_zero':'零点组','anchor_scale':'比例因子组','anchor_cell':'晶胞组','anchor_gaussian':'Gaussian峰形组','anchor_lorentzian':'Lorentzian峰形组','anchor_coordinates':'坐标组','anchor_thermal':'热参数组','authorize_coordinates':'申请坐标精修','authorize_thermal':'申请热参数精修','authorize_lorentzian':'申请Lorentzian精修'}.get(gate['stage'],gate['stage'])
                    self.gate_text.set(label+' | VLM: '+{'accept':'建议接受','rollback':'建议回退','pause':'建议暂停'}[proposal['gate']]+' / '+proposal['morphology']+'\n'+gate['details'][:300]+'\n'+proposal['reason'][:260])
                    for action,button in self.gate_buttons.items():button.configure(state='disabled' if action=='accept' and not gate['allow_accept'] else 'normal')
                elif not gate:
                    self.gate_request=None
                    for button in self.gate_buttons.values():button.configure(state='disabled')
                if self.running and not self.export_only:self.state.set(d.get('message','运行中')+'（报告将在计算结束后生成）')
                self.show_assessment(d)
                if not self.running and (self.folder/'curves.csv').is_file():self.zoom_button.configure(state='normal')
                self.write('history','\n'.join(f"{v.get('stage')}  #{v.get('attempt')}  Rwp={v.get('rwp')}  Δrel={v.get('relative_change')}  {v.get('errors',[])}" for v in d.get('history',[]))+'\n\n'+structure_summary(d))
                self.write('expert',json.dumps(d.get('advice',[]),ensure_ascii=False,indent=2))
                self.load_preview(self.folder/'fit.png')
            except (OSError,ValueError,tk.TclError):pass
            log=self.worker_log
            try:
                stat=log.stat()
                stamp=(stat.st_size,stat.st_mtime_ns)
                if stamp!=self.log_stamp:
                    reset=self.log_stamp is not None and stat.st_size<=self.log_stamp[0]
                    with log.open(encoding='utf-8',errors='replace') as stream:
                        if not reset:stream.seek(self.log_offset)
                        self.write('log',stream.read(),append=not reset)
                        self.log_offset=stream.tell()
                    self.log_stamp=stamp
            except OSError:
                pass
        try:
            while True:
                event,msg=self.events.get_nowait();self.running=False;self.process=None
                self.bar.stop()
                self.bar.pack_forget()
                self.start_button.configure(state='normal');self.stop_button.configure(state='disabled')
                if event=='error':self.state.set(msg);messagebox.showerror('运行未完成',msg)
                else:
                    if (self.folder/'curves.csv').is_file():self.zoom_button.configure(state='normal')
                    try:
                        result=json.loads((self.folder/'status.json').read_text(encoding='utf-8'))
                        self.show_assessment(result)
                        self.state.set(result.get('message','已保存报告和参数表。'))
                    except (OSError,ValueError):self.state.set('已保存报告和参数表。')
                    self.show_html_report()
        except queue.Empty:pass
        self.root.after(1000,self.poll)
    def load_preview(self,path):
        from PIL import Image

        if not path.is_file():return
        mtime=path.stat().st_mtime_ns
        if self.image_mtime==mtime:return
        with Image.open(path) as source:
            self.preview_image=source.convert('RGB')
        self.image_mtime=mtime
        self.queue_preview()
    def queue_preview(self,event=None):
        if self.preview_resize is not None:
            self.root.after_cancel(self.preview_resize)
        self.preview_resize=self.root.after(45,self.draw_preview)
    def draw_preview(self):
        self.preview_resize=None
        width=self.preview.winfo_width()-12
        height=self.preview.winfo_height()-12
        if self.preview_image is None or min(width,height)<24:return
        from PIL import Image, ImageTk

        picture=self.preview_image.copy()
        picture.thumbnail((width,height),Image.Resampling.LANCZOS)
        self.photo=ImageTk.PhotoImage(picture,master=self.root)
        self.plotlabel.configure(image=self.photo,text='')
    def show_composition(self,heading,fractions,mapping=None):
        mapping=mapping or {}
        self.mass_status.set(heading or '精修结果生成后显示各相质量分数')
        rows=[]
        for name,(value,sigma) in fractions.items():
            phase_id=name.removeprefix('Phase_')
            mass=f'{100*value:.2f}%' if isinstance(value,(int,float)) else '—'
            uncertainty=f'{100*sigma:.3f} 个百分点' if isinstance(sigma,(int,float)) else '—'
            rows.append((phase_id,mapping.get(name,name),mass,uncertainty))
        report_rows=tuple(rows)
        if report_rows==self.mass_rows:return
        self.mass_table.delete(*self.mass_table.get_children())
        for index,row in enumerate(report_rows):
            self.mass_table.insert('','end',values=row,tags=('alternate',) if index%2 else ())
        self.mass_rows=report_rows
    def show_assessment(self,state):
        result=assessment(state)
        self.quality_status.set(result['numerical']+'  |  物理检查：'+result['physical']+'  |  最终审图：'+result['visual'])
        self.review_details.set('\n'.join(([result['rollback']] if result['rollback'] else [])+result['review_items']))
        rwp=state.get('current',{}).get('rwp')
        candidate=state.get('candidate',{}).get('rwp')
        self.metrics.set(f'{rwp:.4f}%' if isinstance(rwp,(int,float)) else '—')
        self.candidate_metric.set(f'候选 Rwp：{candidate:.4f}%' if isinstance(candidate,(int,float)) else '')
        m=state.get('mass_fractions',{});mapping=state.get('phase_mapping',self.phase_mapping)
        self.show_composition(result['mass_label'] if m else '',m,mapping)
        diagnostics=state.get('input_diagnostics',{})
        source=diagnostics.get('instrument_source')
        profile=diagnostics.get('instrument_profile',{})
        name=profile.get('name') or profile.get('source_file')
        self.run_instrument.set('仪器参数：'+source+(' · '+name if name else '') if source else '')
    def open_plot(self):
        if not self.folder:return
        import numpy as np
        from matplotlib.figure import Figure
        from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg,NavigationToolbar2Tk
        from publication_exports import draw_fit
        import csv

        try:
            curves=np.loadtxt(self.folder/'curves.csv',delimiter=',',skiprows=1,ndmin=2)
            if curves.shape[1]!=5 or len(curves)<2 or not np.isfinite(curves).all():
                raise ValueError('曲线数据需要完整的 2θ、观测、计算、背景和差谱列')
        except (OSError,ValueError) as exc:
            messagebox.showerror('无法打开差谱',str(exc),parent=self.root)
            return
        window=tk.Toplevel(self.root,background=WHITE)
        window.title(APP_NAME+' · 拟合与差谱 · '+self.folder.name)
        window.geometry('1000x680')
        figure=Figure(figsize=(10,6),layout='constrained',facecolor=WHITE)
        reflections=[]
        reflection_file=self.folder/'reflections.csv'
        if reflection_file.is_file():
            with reflection_file.open(encoding='utf-8',newline='') as stream:
                reflections=list(csv.reader(stream))[1:]
        draw_fit(figure,curves,reflections)
        chart=FigureCanvasTkAgg(figure,master=window)
        ttk.Label(window,text='用放大镜框选区域，手形工具平移，房屋图标恢复全图。').pack(anchor='w',padx=8,pady=4)
        toolbar=NavigationToolbar2Tk(chart,window,pack_toolbar=False)
        toolbar.pack(side='bottom',fill='x')
        chart.get_tk_widget().pack(fill='both',expand=True)
        chart.draw_idle()
    def open_result(self,file):
        if not self.folder:
            messagebox.showinfo('尚无结果','请先运行精修，或选择已有结果目录。')
            return
        p=self.folder/file if file else self.folder
        if not p.exists():
            if self.running:
                messagebox.showinfo('正在生成','请等待计算和报告导出结束。')
            else:
                messagebox.showerror('找不到结果文件',f'{p}\n如有已保存的 GSAS-II 项目，可用“导出已有结果的报告与参数”重新生成。')
            return
        try:
            os.startfile(str(p))
        except OSError as exc:
            messagebox.showerror('无法打开结果',f'{p}\n{exc}')
    def open_evidence(self):
        if self.folder and self.gate_request:
            for item in self.gate_request['evidence']:os.startfile(str(self.folder/item['operator_path']))
    def respond_gate(self,action):
        if not self.gate_request or not self.folder:return
        gate=self.gate_request
        if action=='accept' and not self.reviewed.get():messagebox.showinfo('需要审图','请先打开本次证据图并勾选已审阅');return
        if action=='accept' and gate['requires_model_approval'] and not self.model_reliable.get():messagebox.showinfo('需要模型确认','只有确认模型可靠后才可测试坐标/热参数');return
        if action=='accept' and not gate['allow_accept']:return
        if action=='accept' and gate.get('stage')=='raw_screen' and self.background_shape.get()=='采用 VLM 判断' and gate['proposal'].get('background_shape','unclear')=='unclear':
            messagebox.showinfo('请选择背景类型','VLM 未明确判断，请审图并选择平整或非平整背景');return
        from visual_gate import atomic
        atomic(self.folder/'gate_response.json',{'id':gate['id'],'action':action,'note':self.gate_note.get(),'model_reliable':self.model_reliable.get(),'background_shape':{'平整：6–12阶':'flat','非平整：13–20阶':'nonflat'}.get(self.background_shape.get())})
        self.state.set('已提交操作者决定：'+action)
    def close(self):
        if self.running:messagebox.showinfo('正在计算','请先点击停止，等待当前计算结束和报告生成后再关闭');return
        self.root.destroy()

if __name__=='__main__':
    root=tk.Tk();App(root)
    if '--smoke-test' in sys.argv:
        root.withdraw();root.update();root.after(100,root.destroy)
    root.mainloop()
