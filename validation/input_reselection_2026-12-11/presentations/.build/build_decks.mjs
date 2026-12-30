import fs from 'node:fs/promises';
import path from 'node:path';
import {pathToFileURL} from 'node:url';
import {Presentation,PresentationFile} from 'file:///C:/Users/Lee/.cache/codex-runtimes/codex-primary-runtime/dependencies/node/node_modules/@oai/artifact-tool/dist/artifact_tool.mjs';

const BASE='C:/Users/Lee/Desktop/Huni/FLAAP/validation/input_reselection_2026-12-11/presentations';
const SKILL='C:/Users/Lee/.codex/plugins/cache/openai-primary-runtime/presentations/26.1123.11515/skills/presentations';
process.env.RUNTIME_NODE_MODULES='C:/Users/Lee/.cache/codex-runtimes/codex-primary-runtime/dependencies/node/node_modules';
const {finalizePresentation}=await import(pathToFileURL(SKILL+'/container_tools/artifact_tool_utils.mjs').href);
const FONT='Malgun Gothic',INK='#163047',ACCENT='#007E87',MUTED='#506578',PALE='#F0F5F8';
const all=JSON.parse(await fs.readFile(BASE+'/.build/content.json','utf8'));
const only=process.argv.slice(2);
const decks=only.length?all.filter(d=>only.includes(d.id)):all;
await fs.mkdir(BASE+'/decks',{recursive:true});await fs.mkdir(BASE+'/previews',{recursive:true});
function text(s,value,x,y,w,h,size=18,bold=false,color=INK){
  const sh=s.shapes.add({geometry:'textbox',position:{left:x,top:y,width:w,height:h},fill:'none',line:{fill:'none',width:0}});
  sh.text=String(value);sh.text.style={fontSize:`${size}pt`,typeface:FONT,color,bold,wrap:true,autoFit:'none',insets:0};return sh;
}
function line(s,x,y,w,color=ACCENT){s.shapes.add({geometry:'rect',position:{left:x,top:y,width:w,height:3},fill:color,line:{fill:'none',width:0}});}
async function image(s,file,x,y,w,h,alt=''){
  const data=await fs.readFile(file);
  s.images.add({blob:new Uint8Array(data),contentType:'image/png',alt:alt||path.basename(file),fit:'contain',position:{left:x,top:y,width:w,height:h}});
}
function paras(s,items,x,y,w,size=18,gap=24){
  let yy=y;
  for(const item of items){
    if(!item)continue;
    // Estimate with installed Malgun text bounds; generous frames are checked again by PowerPoint.
    const weighted=Array.from(item).reduce((a,c)=>a+(/[\u2E80-\uFFFF]/.test(c)?1:.54),0);
    const n=Math.max(1,Math.ceil(weighted/(w/(size*1.333*.97))));
    const hh=n*size*1.333*1.33+7;
    text(s,item,x,yy,w,hh,size,false,INK);yy+=hh+gap;
  }
  return yy;
}
function table(s,headers,rows,x,y,w,h,weights=null,size=18){
  const values=[headers,...rows].map(r=>r.map(v=>String(v??'미확보'))),n=headers.length;
  weights=weights||(n===2?[1,1.5]:n===3?[1.2,1.5,1.1]:[1.5,1,1,1]);
  const sum=weights.reduce((a,b)=>a+b,0);
  const t=s.tables.add({rows:values.length,columns:n,left:x,top:y,width:w,height:h,columnWidths:weights.map(v=>w*v/sum),values});
  t.borders.assign({fill:'#D0DCE3',width:.7,style:'solid'});
  for(let r=0;r<values.length;r++)for(let c=0;c<n;c++){
    const cell=t.getCell(r,c);cell.fill=r===0?INK:(r%2?PALE:'#FFFFFF');
    cell.text.style={fontSize:`${r===0?17:size}pt`,typeface:FONT,bold:r===0,color:r===0?'#FFFFFF':INK,wrap:true,autoFit:'none'};
  }
  return t;
}
const receipts=[];
for(const d of decks){
  const p=Presentation.create({slideSize:{width:1280,height:720}}),tables=[];
  const renderDir=BASE+'/previews/'+d.id;await fs.mkdir(renderDir,{recursive:true});
  for(let i=0;i<d.slides.length;i++){
    const c=d.slides[i],s=p.slides.add();s.background.fill='#FFFFFF';s.speakerNotes.text=c.notes;
    const foot=`${d.id}   ·   ${i+1} / ${d.slides.length}   ·   2026-12-11`;
    text(s,foot,50,682,850,22,11,false,MUTED);
    if(c.kind==='cover'){
      text(s,'FLAAP VALIDATION   '+d.id,50,47,650,35,16,true,ACCENT);
      text(s,c.title,50,128,650,212,40,true,INK);line(s,50,350,90);
      paras(s,c.lines.slice(0,2),50,379,615,20,16);
      text(s,c.lines[2]||'',50,512,615,128,17,false,MUTED);
      if(c.image){await image(s,c.image,718,115,512,475,c.caption);text(s,c.caption,718,608,512,50,12,false,MUTED);}
    }else{
      text(s,c.title,50,35,1180,74,32,true);line(s,50,116,1180,'#D0DCE3');
      if(c.kind==='image_text'){
        await image(s,c.image,50,143,766,479,c.caption);
        text(s,c.caption,50,637,766,29,12,false,MUTED);
        if(c.rows){table(s,['항목','값'],c.rows,850,156,380,Math.min(470,48*(c.rows.length+1)),[1,1.2],15);tables.push(i+1);}
        if(c.lines)paras(s,c.lines,850,158,380,18,26);
      }else if(c.kind==='figures'){
        const n=c.images.length;
        for(let j=0;j<n;j++){
          const w=n===1?1180:578,x=n===1?50:50+j*602;
          await image(s,c.images[j],x,144,w,463,c.captions?.[j]);
          text(s,c.captions?.[j]||'',x,616,w,28,12,false,MUTED);
        }
        if(c.lines?.length)text(s,c.lines.join(' '),50,648,1180,28,13,false,MUTED);
      }else if(c.kind==='table'){
        const rowCount=c.rows.length+1;
        const ht=Math.min(370,Math.max(210,rowCount*70));
        table(s,c.headers,c.rows,50,151,1180,ht,null,18);tables.push(i+1);
        if(c.lines)paras(s,c.lines,50,151+ht+30,1180,17,12);
      }
    }
    await fs.writeFile(renderDir+`/slide-${String(i+1).padStart(2,'0')}.json`,JSON.stringify(c,null,2));
  }
  const buildStamp=Date.now();
  const candidate=BASE+'/.build/'+d.id+'.'+buildStamp+'.pptx';
  await(await PresentationFile.exportPptx(p)).save(candidate);
  const finalPath=BASE+'/decks/'+d.id+'.pptx';
  // A validated previous revision stays available; finalizer never overwrites files.
  let dest=finalPath;
  try{await fs.access(dest);await fs.mkdir(BASE+'/.build/prior_revisions',{recursive:true});await fs.rename(dest,BASE+'/.build/prior_revisions/'+d.id+'.'+buildStamp+'.pptx');}catch(e){if(e.code!=='ENOENT')throw e;}
  const result=await finalizePresentation({workspaceDir:BASE,candidatePath:candidate,finalPath:dest,
    pythonExecutable:'C:/Users/Lee/AppData/Local/Programs/Python/Python310/python.exe',
    integrityValidatorPath:SKILL+'/container_tools/inspect_presentation_package_integrity.py',
    layoutValidatorPath:SKILL+'/container_tools/inspect_presentation_layout_geometry.py',
    layoutArgs:['--expected-slide-size-emu','12192000,6858000','--validate-heading-fit',...tables.flatMap(n=>['--require-native-table-slide',String(n)])],
    requiredNativeTableOwnerSlides:tables,fontPolicy:{basis:'design',families:[FONT]},
    verifyArtifactToolImport:true,receiptPath:BASE+'/.build/'+d.id+'.'+Date.now()+'.validation.json'});
  for(let i=0;i<p.slides.items.length;i++){
    const png=await p.export({slide:p.slides.items[i],format:'png',scale:1.25});
    await fs.writeFile(renderDir+`/slide-${String(i+1).padStart(2,'0')}.png`,new Uint8Array(await png.arrayBuffer()));
  }
  receipts.push({id:d.id,path:dest,slides:d.slides.length,tables,variants:d.variants});
  await fs.writeFile(BASE+'/.build/build_receipts.json',JSON.stringify(receipts,null,2));
  console.log('DONE',d.id,d.slides.length,'slides',dest);
}
