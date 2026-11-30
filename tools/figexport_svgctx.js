// figexport_svgctx.js -- a canvas-shaped context that records SVG.
//
// SHARED. make_report.jl and make_mulan32_page.jl both inline this, so the
// paper's figures and the Birrindudu page come out of one recorder rather
// than two that drift. This project has already paid for a duplicated
// parameter surface once; a second SVG writer would be the same mistake.
//
// It implements the subset of the 2D context the figures use. It is
// self-contained except for FS(), the font scaler, which the including
// page defines.
function SVGCtx(w, h, bg){
  this.w=w; this.h=h; this.out=[]; this.depth=0; this.stack=[]; this.clipn=0;
  this.defs=[]; this.d=''; this.start=null;
  this.fillStyle='#000'; this.strokeStyle='#000'; this.lineWidth=1;
  this.font=FS(10)+'px monospace'; this.textAlign='left'; this.textBaseline='alphabetic';
  this.globalAlpha=1; this._dash=null;
  this.bg=bg;
  // one real context, used ONLY for measureText: the drawing code sizes a
  // legend box from it and an estimate would misplace the box
  const c=document.createElement('canvas'); this._m=c.getContext('2d');
}
SVGCtx.prototype._esc=function(t){return String(t).replace(/&/g,'&amp;').replace(/</g,'&lt;').replace(/>/g,'&gt;');};
SVGCtx.prototype._op=function(){
  let a='';
  if(this.globalAlpha<1) a=' opacity="'+this.globalAlpha.toFixed(3)+'"';
  return a;
};
SVGCtx.prototype._dashAttr=function(){
  return (this._dash && this._dash.length) ? ' stroke-dasharray="'+this._dash.join(',')+'"' : '';
};
SVGCtx.prototype.save=function(){
  this.stack.push({d:this.depth, fs:this.fillStyle, ss:this.strokeStyle, lw:this.lineWidth,
                   f:this.font, ta:this.textAlign, tb:this.textBaseline,
                   ga:this.globalAlpha, dash:this._dash});
};
SVGCtx.prototype.restore=function(){
  const s=this.stack.pop(); if(!s) return;
  while(this.depth>s.d){ this.out.push('</g>'); this.depth--; }
  this.fillStyle=s.fs; this.strokeStyle=s.ss; this.lineWidth=s.lw; this.font=s.f;
  this.textAlign=s.ta; this.textBaseline=s.tb; this.globalAlpha=s.ga; this._dash=s.dash;
};
SVGCtx.prototype.translate=function(x,y){ this.out.push('<g transform="translate('+x+','+y+')">'); this.depth++; };
SVGCtx.prototype.rotate=function(a){ this.out.push('<g transform="rotate('+(a*180/Math.PI)+')">'); this.depth++; };
SVGCtx.prototype.setLineDash=function(a){ this._dash=(a&&a.length)?a.slice():null; };
SVGCtx.prototype.beginPath=function(){ this.d=''; this.start=null; };
SVGCtx.prototype.closePath=function(){ this.d+=' Z'; };
SVGCtx.prototype.moveTo=function(x,y){ this.d+=' M'+x+' '+y; this.start=[x,y]; };
SVGCtx.prototype.lineTo=function(x,y){ this.d+=(this.d?' L':' M')+x+' '+y; };
SVGCtx.prototype.bezierCurveTo=function(a,b,c,d,e,f){ this.d+=' C'+a+' '+b+' '+c+' '+d+' '+e+' '+f; };
SVGCtx.prototype.rect=function(x,y,w,h){
  this.d+=' M'+x+' '+y+' L'+(x+w)+' '+y+' L'+(x+w)+' '+(y+h)+' L'+x+' '+(y+h)+' Z';
};
SVGCtx.prototype.arc=function(cx,cy,r,a0,a1){
  // the drawing code only ever draws full circles with arc()
  this.d+=' M'+(cx-r)+' '+cy+' a'+r+','+r+' 0 1,0 '+(2*r)+',0 a'+r+','+r+' 0 1,0 '+(-2*r)+',0';
};
SVGCtx.prototype.fill=function(){
  if(!this.d) return;
  this.out.push('<path d="'+this.d.trim()+'" fill="'+this.fillStyle+'"'+this._op()+'/>');
};
SVGCtx.prototype.stroke=function(){
  if(!this.d) return;
  this.out.push('<path d="'+this.d.trim()+'" fill="none" stroke="'+this.strokeStyle+
                '" stroke-width="'+this.lineWidth+'"'+this._dashAttr()+this._op()+'/>');
};
SVGCtx.prototype.fillRect=function(x,y,w,h){
  this.out.push('<rect x="'+x+'" y="'+y+'" width="'+Math.max(0,w)+'" height="'+Math.max(0,h)+
                '" fill="'+this.fillStyle+'"'+this._op()+'/>');
};
SVGCtx.prototype.strokeRect=function(x,y,w,h){
  this.out.push('<rect x="'+x+'" y="'+y+'" width="'+Math.max(0,w)+'" height="'+Math.max(0,h)+
                '" fill="none" stroke="'+this.strokeStyle+'" stroke-width="'+this.lineWidth+'"'+
                this._dashAttr()+this._op()+'/>');
};
SVGCtx.prototype.clearRect=function(){ /* the export fills its ground once */ };
SVGCtx.prototype.clip=function(){
  const id='c'+(++this.clipn);
  this.defs.push('<clipPath id="'+id+'"><path d="'+this.d.trim()+'"/></clipPath>');
  this.out.push('<g clip-path="url(#'+id+')">'); this.depth++;
};
SVGCtx.prototype.measureText=function(t){ this._m.font=this.font; return this._m.measureText(t); };
SVGCtx.prototype.fillText=function(t,x,y){
  const anc={left:'start',center:'middle',right:'end'}[this.textAlign]||'start';
  const bl={top:'hanging',middle:'central',bottom:'auto',alphabetic:'auto'}[this.textBaseline]||'auto';
  const m=/(\d+(?:\.\d+)?)px\s+(.*)$/.exec(this.font)||[];
  this.out.push('<text x="'+x+'" y="'+y+'" fill="'+this.fillStyle+
    '" font-size="'+(m[1]||10)+'" font-family="'+this._esc(m[2]||'monospace')+
    '" text-anchor="'+anc+'" dominant-baseline="'+bl+'"'+this._op()+'>'+this._esc(t)+'</text>');
};
SVGCtx.prototype.toSVG=function(){
  while(this.depth>0){ this.out.push('</g>'); this.depth--; }
  // 180 mm wide by the brief; w and h are CSS px and become the viewBox, so
  // the drawing is resolution-independent and the physical size is stated.
  return '<?xml version="1.0" encoding="UTF-8"?>\n'+
    '<svg xmlns="http://www.w3.org/2000/svg" width="180mm" height="'+
    (this.h*180/this.w).toFixed(2)+'mm" viewBox="0 0 '+this.w+' '+this.h+'">'+
    (this.defs.length?'<defs>'+this.defs.join('')+'</defs>':'')+
    '<rect width="'+this.w+'" height="'+this.h+'" fill="'+this.bg+'"/>'+
    this.out.join('')+'</svg>';
};

// =================================================== figure export, in page
// 180 mm at 600 dpi is 4252 px. 1063 CSS px at an integer scale of 4 gives
// exactly that, and an integer scale means nothing is resampled. The panels
// are drawn by the SAME functions the page uses, into regions of one
// offscreen canvas -- not screenshotted -- so a figure and the page cannot
// differ.
const FIG_CSSW=1063, FIG_SCALE=4;

// The key is read back out of the page's own #key element, so the exported
// key cannot drift from the one on screen. Reading the DOM beats keeping a
// second list in step.
function keyItems(){
  const out=[];
  document.querySelectorAll('#key > span').forEach(sp=>{
    const i=sp.querySelector('i');
    if(!i){ out.push({label:sp.textContent.trim(), fill:null}); return; }
    const cs=getComputedStyle(i);
    out.push({label:sp.textContent.trim(), fill:cs.backgroundColor,
              ring:cs.borderTopColor,
              hollow:parseFloat(cs.borderTopWidth||'0')>0.5});
  });
  return out;
}

