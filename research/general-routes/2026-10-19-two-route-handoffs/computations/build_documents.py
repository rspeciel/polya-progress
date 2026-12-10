"""Rebuild the four complete route documents from any working directory.

Overwrites their PDFs and build receipts. Uses existing pdfLaTeX/mf-nowin,
downloads official RSFS font sources/Type1 files only into a temporary folder,
and generates missing metrics there. No package/system installation or source
edits. Compilation is not mathematical verification.
"""
from pathlib import Path
import concurrent.futures,hashlib,json,os,re,shutil,subprocess,tempfile,urllib.request,zipfile
package=Path(__file__).resolve().parents[1];comp=package/'computations'
with tempfile.TemporaryDirectory(prefix='polya-route-fonts-') as fontdir:
    assets=Path(fontdir);url='https://mirrors.ctan.org/fonts/rsfs.zip';archive=assets/'rsfs.zip'
    with urllib.request.urlopen(url,timeout=45) as response:archive.write_bytes(response.read())
    fonts={}
    with zipfile.ZipFile(archive) as z:
        for item in z.infolist():
            if Path(item.filename).suffix in {'.mf','.pfb','.map'}:
                target=assets/Path(item.filename).name;target.write_bytes(z.read(item));fonts[target.name]=hashlib.sha256(target.read_bytes()).hexdigest()
    env=os.environ.copy();env['MFINPUTS']=str(assets)+'//:';env['MKTEXFMT']='0'
    for size in [5,7,10]:
        command=r'\input plain; input modes; mode:=ljfour; input rsfs'+str(size)
        run=subprocess.run(['/Library/TeX/texbin/mf-nowin','-ini','-interaction=nonstopmode','-jobname=rsfs'+str(size),command],cwd=assets,env=env,capture_output=True,text=True)
        assert run.returncode==0,run.stdout[-5000:]+run.stderr[-1000:]
        tfm=assets/f'rsfs{size}.tfm';assert tfm.exists(),run.stdout+'\nFILES:'+str(list(assets.iterdir()));fonts[tfm.name]=hashlib.sha256(tfm.read_bytes()).hexdigest()
    def build(source):
        b=source.read_bytes();assert not re.search(rb'\\(?:write18|input|include|openout|directlua)\b',b)
        with tempfile.TemporaryDirectory(prefix='polya-route-build-') as scratch:
            buildenv=os.environ.copy();buildenv['TFMFONTS']=str(assets)+'//:';buildenv['T1FONTS']=str(assets)+'//:';buildenv['TEXFONTMAPS']=str(assets)+'//:'
            tex=r'\pdfmapfile{+rsfs.map}\input{'+str(source.resolve())+'}'
            for i in range(3):
                run=subprocess.run(['/Library/TeX/texbin/pdflatex','-no-shell-escape','-interaction=nonstopmode','-halt-on-error','-jobname',source.stem,'-output-directory',scratch,tex],stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,env=buildenv)
                if run.returncode:raise RuntimeError(source.name+'\n'+run.stdout[-7000:])
            log=(Path(scratch)/(source.stem+'.log')).read_text(errors='replace');diags=[x for x in log.splitlines() if re.search(r'Warning|Overfull|Underfull|Missing character|^!',x)]
            pdf=Path(scratch)/(source.stem+'.pdf');assert pdf.stat().st_size>0;output=source.with_suffix('.pdf');shutil.copyfile(pdf,output)
            info=subprocess.check_output(['pdfinfo',str(output)],text=True);pages=int(re.search(r'^Pages:\s+(\d+)',info,re.M).group(1))
            record={'date_pacific':'2026-10-19','source':source.name,'source_sha256':hashlib.sha256(b).hexdigest(),'pdf':output.name,'pdf_sha256':hashlib.sha256(output.read_bytes()).hexdigest(),'pages':pages,'passes':3,'engine':'pdfLaTeX','shell_escape':False,'final_diagnostics':diags,'temporary_font_assets':{'source':url,'archive_sha256':hashlib.sha256(archive.read_bytes()).hexdigest(),'files':fonts,'metrics_generation':'Existing mf-nowin in initialization mode, existing plain/modes inputs, mode ljfour; all generated inputs/outputs in temporary font directory.','scope':'Temporary font assets/map only; no TeX package/system installation or source edits.'},'scope':'Compilation/final-log checks, no full proof audit, detailed PDF visual review or numerical certificate.'}
            (comp/(source.stem+'_build.json')).write_text(json.dumps(record,indent=2)+'\n');return {k:record[k] for k in ['source','pages','final_diagnostics','source_sha256']}
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        for result in pool.map(build,sorted(package.glob('*.tex'))):print(json.dumps(result,indent=2),flush=True)
