/* Optional WebGL2 scene backend. 3D positions are transformed in double
 * precision on the CPU, then batched into screen-space particle sprites with
 * depth testing. The existing CPU renderer remains the compatibility fallback. */
(() => {
  const CELL_M = 1099511627776;
  const COLORS = {
    CosmicWeb: [0.49, 0.66, 1], GalaxyCluster: [0.34, 0.82, 0.77],
    Galaxy: [1, 0.82, 0.40], StellarSystem: [1, 0.62, 0.35],
    Star: [1, 0.96, 0.76], PlanetarySystem: [0.60, 0.90, 0.63],
    Planet: [0.83, 0.55, 1], Universe: [0.91, 0.91, 0.94]
  };
  const VERTEX = `#version 300 es
    precision highp float;
    in vec3 a_center; in vec3 a_color; in float a_radius;
    uniform float u_aspect; uniform float u_tan_half_fov;
    uniform float u_fpx; uniform float u_log_far;
    out vec3 v_color; out vec3 v_center;
    void main() {
      float z=max(a_center.z, 0.000001);
      float depth=log2(1.0+z)/u_log_far;
      gl_Position=vec4(a_center.x/(z*u_tan_half_fov*u_aspect),
                       a_center.y/(z*u_tan_half_fov), depth*2.0-1.0, 1.0);
      // Physical radii can be zero or sub-pixel. Enforce a small display-only
      // minimum, while capping large glyphs to keep fragment cost bounded.
      float renderRadius=clamp(a_radius,z*4.5/u_fpx,z*32.0/u_fpx);
      gl_PointSize=2.0*u_fpx*renderRadius/z;
      v_color=a_color; v_center=a_center;
    }`;
  const FRAGMENT = `#version 300 es
    precision highp float;
    in vec3 v_color; in vec3 v_center;
    uniform float u_log_far; uniform vec3 u_light_camera;
    out vec4 out_color;
    void main() {
      vec2 q=gl_PointCoord*2.0-1.0;
      float r2=dot(q,q);
      if(r2>1.0) discard;
      // A compact, camera-facing disk is a robust visual proxy for catalog
      // particles whose physical radius is zero or far below pixel scale.
      vec3 normal=normalize(vec3(q.x,-q.y,sqrt(max(0.0,1.0-r2))));
      float lambert=max(0.0,dot(normal,normalize(u_light_camera)));
      // Keep the catalog hue legible at cosmological distances; lighting adds
      // form without extinguishing the pixels against the near-black canvas.
      float core=0.72+0.28*lambert;
      float halo=0.36*exp(-r2*3.2);
      gl_FragDepth=clamp(log2(1.0+v_center.z)/u_log_far,0.0,1.0);
      out_color=vec4(v_color*(core+halo),1.0);
    }`;
  const LINE_VERTEX = `#version 300 es
    precision highp float; in vec3 a_pos;
    uniform float u_aspect; uniform float u_tan_half_fov; uniform float u_log_far;
    void main(){float z=max(a_pos.z,0.000001);float d=log2(1.0+z)/u_log_far;
      gl_Position=vec4(a_pos.x/(z*u_tan_half_fov*u_aspect),a_pos.y/(z*u_tan_half_fov),d*2.0-1.0,1.0);}`;
  const LINE_FRAGMENT = `#version 300 es
    precision highp float; out vec4 out_color;
    void main(){out_color=vec4(0.22,0.30,0.43,1.0);}`;

  function create(canvas) {
    let gl;
    try { gl=canvas.getContext("webgl2",{alpha:false,antialias:true,depth:true,powerPreference:"low-power"}); }
    catch (_) { return null; }
    if(!gl) return null;
    function shader(type,source){const s=gl.createShader(type);gl.shaderSource(s,source);gl.compileShader(s);if(!gl.getShaderParameter(s,gl.COMPILE_STATUS))throw Error(gl.getShaderInfoLog(s));return s;}
    function program(vs,fs){const p=gl.createProgram();gl.attachShader(p,shader(gl.VERTEX_SHADER,vs));gl.attachShader(p,shader(gl.FRAGMENT_SHADER,fs));gl.linkProgram(p);if(!gl.getProgramParameter(p,gl.LINK_STATUS))throw Error(gl.getProgramInfoLog(p));return p;}
    let points, lines;
    try { points=program(VERTEX,FRAGMENT); lines=program(LINE_VERTEX,LINE_FRAGMENT); }
    catch (_) { return null; }
    const vao=gl.createVertexArray();gl.bindVertexArray(vao);
    const centerBuffer=gl.createBuffer(), colorBuffer=gl.createBuffer(), radiusBuffer=gl.createBuffer();
    function attribute(buffer,name,size,type=gl.FLOAT){gl.bindBuffer(gl.ARRAY_BUFFER,buffer);const loc=gl.getAttribLocation(points,name);gl.enableVertexAttribArray(loc);gl.vertexAttribPointer(loc,size,type,false,0,0);gl.vertexAttribDivisor(loc,1);}
    attribute(centerBuffer,"a_center",3);attribute(colorBuffer,"a_color",3);attribute(radiusBuffer,"a_radius",1);
    gl.bindVertexArray(null);
    const lineVao=gl.createVertexArray(),lineBuffer=gl.createBuffer(),linePoints=new Float32Array(72);gl.bindVertexArray(lineVao);gl.bindBuffer(gl.ARRAY_BUFFER,lineBuffer);gl.bufferData(gl.ARRAY_BUFFER,linePoints.byteLength,gl.DYNAMIC_DRAW);const lineLoc=gl.getAttribLocation(lines,"a_pos");gl.enableVertexAttribArray(lineLoc);gl.vertexAttribPointer(lineLoc,3,gl.FLOAT,false,0,0);gl.bindVertexArray(null);
    let width=0,height=0,renderMs=0,gpuMs=null,projected=0,fragments=0,objects=[];
    const timerExt=gl.getExtension("EXT_disjoint_timer_query_webgl2"),gpuQueries=timerExt?Array.from({length:4},()=>gl.createQuery()):[],gpuPending=gpuQueries.map(()=>false);
    function pollGpuTiming(){
      if(!timerExt)return;
      for(let i=0;i<gpuQueries.length;i++)if(gpuPending[i]&&gl.getQueryParameter(gpuQueries[i],gl.QUERY_RESULT_AVAILABLE)){
        gpuMs=gl.getParameter(timerExt.GPU_DISJOINT_EXT)?null:gl.getQueryParameter(gpuQueries[i],gl.QUERY_RESULT)/1e6;
        gpuPending[i]=false;
      }
    }
    // Grow-on-demand instance staging arrays and GPU stores. Reuse them across
    // camera frames instead of allocating three typed arrays and reallocating
    // three GPU buffers on every render.
    let instanceCapacity=0,centers=new Float32Array(0),colors=new Float32Array(0),radii=new Float32Array(0);
    function ensureInstanceCapacity(needed){
      if(needed<=instanceCapacity)return;
      instanceCapacity=Math.max(64,2**Math.ceil(Math.log2(needed)));
      centers=new Float32Array(instanceCapacity*3);colors=new Float32Array(instanceCapacity*3);radii=new Float32Array(instanceCapacity);
      gl.bindBuffer(gl.ARRAY_BUFFER,centerBuffer);gl.bufferData(gl.ARRAY_BUFFER,centers.byteLength,gl.DYNAMIC_DRAW);
      gl.bindBuffer(gl.ARRAY_BUFFER,colorBuffer);gl.bufferData(gl.ARRAY_BUFFER,colors.byteLength,gl.DYNAMIC_DRAW);
      gl.bindBuffer(gl.ARRAY_BUFFER,radiusBuffer);gl.bufferData(gl.ARRAY_BUFFER,radii.byteLength,gl.DYNAMIC_DRAW);
    }

    function render(scene,camera,viewport){
      const start=performance.now();
      const requestedWidth=Math.max(64,Math.min(2048,Math.floor(viewport.width)));
      const requestedHeight=Math.max(64,Math.min(2048,Math.floor(viewport.height)));
      if(canvas.width!==requestedWidth||canvas.height!==requestedHeight){
        canvas.width=requestedWidth;canvas.height=requestedHeight;
      }
      // WebGL may allocate a drawing buffer whose dimensions differ from the
      // requested canvas attributes (implementation limits/context loss).
      // All projection, viewport, metrics and picking use the actual buffer.
      width=gl.drawingBufferWidth;height=gl.drawingBufferHeight;
      if(width<=0||height<=0)return {renderMs:performance.now()-start,gpuMs,projected:0,fragments:0,width,height,backend:"WebGL2"};
      gl.viewport(0,0,width,height);gl.enable(gl.DEPTH_TEST);gl.depthFunc(gl.LESS);gl.clearColor(0.024,0.031,0.063,1);gl.clear(gl.COLOR_BUFFER_BIT|gl.DEPTH_BUFFER_BIT);
      const yaw=camera.yaw||0,pitch=camera.pitch||0,sy=Math.sin(yaw),cy=Math.cos(yaw),sp=Math.sin(pitch),cp=Math.cos(pitch);
      const right=[cy,0,-sy],up=[sy*sp,cp,cy*sp],forward=[-sy*cp,sp,-cy*cp];
      const tan=Math.tan((camera.fov_y_rad||1)*0.5),aspect=width/height,fpx=height/(2*tan);
      // A fixed world-space light keeps surface shading independent of camera motion.
      const worldLight=[-0.35,0.45,0.82];
      const lightCamera=[0,1,2].map(axis=>worldLight[0]*[right,up,forward][axis][0]+worldLight[1]*[right,up,forward][axis][1]+worldLight[2]*[right,up,forward][axis][2]);
      const cc=camera.position_cell||[0,0,0],co=camera.position_offset_m||[0,0,0];
      const placed=scene.placed||[];objects=[];let far=1;
      ensureInstanceCapacity(placed.length);
      let count=0;
      for(let i=0;i<placed.length;i++){
        const o=placed[i];if(o.visible===false)continue;
        const p=o.position,c=p.cell||[0,0,0],off=p.offset_m||[0,0,0];
        const dx=Number(BigInt(c[0])-BigInt(cc[0]))*CELL_M+(off[0]-co[0]);
        const dy=Number(BigInt(c[1])-BigInt(cc[1]))*CELL_M+(off[1]-co[1]);
        const dz=Number(BigInt(c[2])-BigInt(cc[2]))*CELL_M+(off[2]-co[2]);
        const vx=dx*right[0]+dy*right[1]+dz*right[2];
        const vy=dx*up[0]+dy*up[1]+dz*up[2];
        const vz=dx*forward[0]+dy*forward[1]+dz*forward[2];
        if(!(vz>0)||!Number.isFinite(vx)||!Number.isFinite(vy)||!Number.isFinite(vz))continue;
        const radius=Math.max(0,Number(o.radius_m)||0),cx=width*.5+fpx*vx/vz,cy=height*.5-fpx*vy/vz;
        if(cx < -64||cx > width+64||cy < -64||cy > height+64)continue;
        const color=COLORS[o.level]||COLORS.CosmicWeb;
        const k=count*3;centers[k]=vx;centers[k+1]=vy;centers[k+2]=vz;
        colors[k]=color[0];colors[k+1]=color[1];colors[k+2]=color[2];radii[count]=radius;
        objects.push({object:o,index:count,radius});far=Math.max(far,vz+radius);count++;
      }
      const logFar=Math.log2(1+far);
      pollGpuTiming();
      const timingIndex=timerExt?gpuPending.findIndex(pending=>!pending):-1;
      if(timingIndex>=0){gpuPending[timingIndex]=true;gl.beginQuery(timerExt.TIME_ELAPSED_EXT,gpuQueries[timingIndex]);}
      gl.useProgram(points);gl.uniform1f(gl.getUniformLocation(points,"u_aspect"),aspect);gl.uniform1f(gl.getUniformLocation(points,"u_tan_half_fov"),tan);gl.uniform1f(gl.getUniformLocation(points,"u_fpx"),fpx);gl.uniform1f(gl.getUniformLocation(points,"u_log_far"),logFar);gl.uniform3fv(gl.getUniformLocation(points,"u_light_camera"),lightCamera);
      gl.bindVertexArray(vao);
      if(count){
        gl.bindBuffer(gl.ARRAY_BUFFER,centerBuffer);gl.bufferSubData(gl.ARRAY_BUFFER,0,centers,0,count*3);
        gl.bindBuffer(gl.ARRAY_BUFFER,colorBuffer);gl.bufferSubData(gl.ARRAY_BUFFER,0,colors,0,count*3);
        gl.bindBuffer(gl.ARRAY_BUFFER,radiusBuffer);gl.bufferSubData(gl.ARRAY_BUFFER,0,radii,0,count);
      }
      if(count)gl.drawArraysInstanced(gl.POINTS,0,1,count);
      gl.bindVertexArray(null);
      const domain=scene.domain;
      if(domain&&viewport.domain_visible!==false&&domain.half_extent_m>0){
        const d=domain.position,dc=d.cell||[0,0,0],doo=d.offset_m||[0,0,0],half=domain.half_extent_m;
        const dw=[0,1,2].map(k=>Number(BigInt(dc[k])-BigInt(cc[k]))*CELL_M+(doo[k]-co[k]));
        const center=[dw[0]*right[0]+dw[1]*right[1]+dw[2]*right[2],dw[0]*up[0]+dw[1]*up[1]+dw[2]*up[2],dw[0]*forward[0]+dw[1]*forward[1]+dw[2]*forward[2]];
        const corners=[];for(let i=0;i<8;i++){
          const x=(i&1)?half:-half,y=(i&2)?half:-half,z=(i&4)?half:-half;
          // Domain bounds are axis-aligned in world space, not camera space.
          // Transform each fixed world-axis corner into the current view; using
          // right/up/forward as the box axes made the boundary rotate with look.
          corners.push([center[0]+x*right[0]+y*right[1]+z*right[2],
            center[1]+x*up[0]+y*up[1]+z*up[2],
            center[2]+x*forward[0]+y*forward[1]+z*forward[2]]);
        }
        let edgeVertices=0;const near=Math.max(1,half*0.04);for(let i=0;i<8;i++)for(const bit of [1,2,4])if((i&bit)===0){
          let a=corners[i],b=corners[i|bit];
          // Clip domain edges at the camera near plane before perspective
          // projection; clamping z in the shader sends behind-camera corners
          // to enormous screen coordinates and creates stray diagonal lines.
          if(a[2]<=near&&b[2]<=near)continue;
          if(a[2]<=near||b[2]<=near){const t=(near-a[2])/(b[2]-a[2]);const hit=a.map((v,k)=>v+(b[k]-v)*t);if(a[2]<=near)a=hit;else b=hit;}
          linePoints.set(a,edgeVertices);linePoints.set(b,edgeVertices+3);edgeVertices+=6;
        }
        if(edgeVertices){
          gl.useProgram(lines);gl.uniform1f(gl.getUniformLocation(lines,"u_aspect"),aspect);gl.uniform1f(gl.getUniformLocation(lines,"u_tan_half_fov"),tan);gl.uniform1f(gl.getUniformLocation(lines,"u_log_far"),logFar);
          gl.bindVertexArray(lineVao);gl.bindBuffer(gl.ARRAY_BUFFER,lineBuffer);gl.bufferSubData(gl.ARRAY_BUFFER,0,linePoints,0,edgeVertices);gl.drawArrays(gl.LINES,0,edgeVertices/3);gl.bindVertexArray(null);
        }
      }
      if(timingIndex>=0)gl.endQuery(timerExt.TIME_ELAPSED_EXT);
      projected=count;fragments=0;renderMs=performance.now()-start;
      return {renderMs,gpuMs,projected,fragments,width,height,backend:"WebGL2"};
    }
    function pick(x,y){
      const tan=Math.tan(((window.__cosmosCamera&&window.__cosmosCamera.fov_y_rad)||1)*.5),aspect=width/height;
      const nx=(2*x/width-1)*aspect*tan,ny=(1-2*y/height)*tan,rayLen=Math.hypot(nx,ny,1),ray=[nx/rayLen,ny/rayLen,1/rayLen];
      let best=null,bestT=Infinity;
      for(const entry of objects){const k=entry.index*3,cx=centers[k],cy=centers[k+1],cz=centers[k+2],r=Math.max(entry.radius,Math.max(1,cz*tan*6/height));const b=cx*ray[0]+cy*ray[1]+cz*ray[2],c2=cx*cx+cy*cy+cz*cz-r*r,disc=b*b-c2;if(disc<0)continue;const t=b-Math.sqrt(disc);if(t>0&&t<bestT){bestT=t;best=entry.object;}}
      return best;
    }
    function metrics(){return {renderMs,gpuMs,projected,fragments,width,height,backend:"WebGL2"};}
    return {render,pick,metrics,backend:"WebGL2"};
  }
  window.CosmosWebGLSceneRenderer={create};
})();
