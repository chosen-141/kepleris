// Decorative transit illustration. Generated texture never enters the survey data.
(() => {
  const ctx = document.querySelector("#sun").getContext("2d");
  const tau = 2 * Math.PI;
  let seed = 24681;
  const random = () => (seed = 16807 * seed % 2147483647) / 2147483647;
  const lut = Float32Array.from({length:65536},random);
  function noise(x,y) {
    const i = Math.floor(x), j = Math.floor(y), k = (i+256*j)&65535;
    x -= i; y -= j;
    x *= x*(3-2*x); y *= y*(3-2*y);
    return (1-y)*(lut[k]*(1-x)+lut[(k+1)&65535]*x)
         + y*(lut[(k+256)&65535]*(1-x)+lut[(k+257)&65535]*x);
  }
  const disk = (x,y,r,color) => {
    ctx.beginPath();
    ctx.arc(x,y,r,0,tau);
    ctx.fillStyle=color;
    ctx.fill();
  };
  const glow = (x,y,r,stops) => {
    const grad = ctx.createRadialGradient(x,y,0,x,y,r);
    for (const [n,c] of stops) grad.addColorStop(n,c);
    disk(x,y,r,grad);
  };
  ctx.scale(2,2);
  for (let i=0;i<830;i++) {
    const x=random()*800, y=random()*320, r=.25+random()**6*.92;
    ctx.globalAlpha = Math.min(x/310,1)*(.18+.78*random());
    if (r>1) glow(x,y,6,[[0,"#b2daff88"],[1,"#629cfa00"]]);
    disk(x,y,r,"#d8e7f9");
  }
  ctx.globalAlpha=1;
  ctx.translate(498,160);
  glow(0,0,286,[[0,"#ffbf7d"],[.37,"#f58645ad"],[.43,"#fc6e3140"],[.68,"#f4763b13"],[1,"#ff714200"]]);
  // Render convection-like structure on a sphere, with a narrow luminous limb.
  const tmp = document.createElement("canvas");
  tmp.width=tmp.height=480;
  const surface = tmp.getContext("2d"), image = surface.createImageData(480,480);
  for (let j=0;j<480;j++) for (let i=0;i<480;i++) {
    const x=(i-240)/210, y=(j-240)/210, r=Math.hypot(x,y);
    const z=Math.sqrt(Math.max(0,1-r*r));
    const a=80+17*x+6*z, b=90+17*y+4*z;
    const u=a+2*noise(a,b), v=b+2*noise(b,a);
    const f=.36*noise(u,v)+.27*noise(u*2,v*2)+.22*noise(5*u,5*v)
          +.15*noise(10*u,10*v)+.12*(random()-.5);
    const h=1.8*(f-.47)+.21*z+.36*Math.exp(-60*Math.abs(1-r));
    const k=(j*480+i)*4;
    image.data[k]=243+115*h;
    image.data[k+1]=139+164*h;
    image.data[k+2]=52+140*h;
    image.data[k+3]=r<1?255:Math.max(0,640*f-140)*Math.exp(-22*(r-1));
  }
  surface.putImageData(image,0,0);
  ctx.drawImage(tmp,-120,-120,240,240);
  ctx.rotate(-.34);
  for (const [rx,ry] of [[390,40],[312,79],[467,123]]) {
    ctx.beginPath();
    ctx.ellipse(0,0,rx,ry,0,0,Math.PI);
    ctx.ellipse(0,0,rx,ry,0,Math.PI,Math.PI+1.26);
    ctx.ellipse(0,0,rx,ry,0,tau-1.26,tau);
    ctx.lineWidth=.7;
    ctx.strokeStyle="#ecf4ff55";
    ctx.stroke();
  }
  disk(-253,30.4,2.8,"#dce1ee");
  disk(192,62.3,2.3,"#ffc79d");
  glow(-81,39,60,[[0,"#070d18"],[.86,"#080c16"],[.95,"#19151c"],[.97,"#472320"],[.985,"#ffc989"],[1,"#ffb46a00"]]);
  const shade=ctx.createLinearGradient(-132,83,-38,1);
  shade.addColorStop(0,"#090e17");
  shade.addColorStop(.73,"#070d18ed");
  shade.addColorStop(1,"#14131900");
  disk(-81,39,60,shade);
})();
