/* Shared three.js helpers for the live figures.
   Needs THREE (r128) and THREE.OrbitControls to be loaded first. */
var LiveFigure = (function () {
  "use strict";
  function css(name) { return getComputedStyle(document.documentElement).getPropertyValue(name).trim(); }
  function bytes(s, Type) {
    var bin = atob(s), buf = new Uint8Array(bin.length);
    for (var i = 0; i < bin.length; i++) buf[i] = bin.charCodeAt(i);
    return new Type(buf.buffer);
  }
  // Charge-map colors, following the textbook convention:
  // red = electron-rich (negative potential), blue = electron-poor (positive potential).
  var NEG = [199 / 255, 41 / 255, 33 / 255], MID = [242 / 255, 240 / 255, 230 / 255], POS = [33 / 255, 84 / 255, 204 / 255];
  function espColor(t, arr, o) {           // t in [-1, 1]
    t = Math.max(-1, Math.min(1, t));
    var a = t < 0 ? NEG : POS, w = Math.abs(t);
    arr[o] = MID[0] + (a[0] - MID[0]) * w; arr[o + 1] = MID[1] + (a[1] - MID[1]) * w; arr[o + 2] = MID[2] + (a[2] - MID[2]) * w;
  }
  // Decode a packed surface. If it carries potentials, color every vertex on the range +-rangeAu.
  function outward(pos, idx) {   // marching cubes wound these triangles inward; flip them so the near side is drawn and lit
    var vol = 0;
    for (var t = 0; t < idx.length; t += 3) {
      var a = 3 * idx[t], b = 3 * idx[t + 1], c = 3 * idx[t + 2];
      vol += pos[a] * (pos[b + 1] * pos[c + 2] - pos[b + 2] * pos[c + 1]) - pos[a + 1] * (pos[b] * pos[c + 2] - pos[b + 2] * pos[c]) + pos[a + 2] * (pos[b] * pos[c + 1] - pos[b + 1] * pos[c]);
    }
    if (vol < 0) for (var u = 0; u < idx.length; u += 3) { var x = idx[u + 1]; idx[u + 1] = idx[u + 2]; idx[u + 2] = x; }
    return idx;
  }
  function surface(s, rangeAu) {
    var q = bytes(s.p, Int16Array), pos = new Float32Array(q.length);
    var R = s.r || 8;   // coordinates were stored as int16 over ±R Å (8 Å unless the surface is larger)
    for (var i = 0; i < q.length; i++) pos[i] = q[i] * R / 32767;
    var g = new THREE.BufferGeometry();
    g.setAttribute("position", new THREE.BufferAttribute(pos, 3));
    g.setIndex(new THREE.BufferAttribute(outward(pos, bytes(s.i, s.w === 4 ? Uint32Array : Uint16Array)), 1));
    g.computeVertexNormals();
    if (s.esp && rangeAu) {
      var v = bytes(s.esp, Int16Array), col = new Float32Array(v.length * 3);
      for (var k = 0; k < v.length; k++) espColor(v[k] / 40000 / rangeAu, col, 3 * k);
      g.setAttribute("color", new THREE.BufferAttribute(col, 3));
    }
    return g;
  }
  function stick(a, b, r, mat) {
    var d = new THREE.Vector3().subVectors(b, a), len = d.length();
    var m = new THREE.Mesh(new THREE.CylinderGeometry(r, r, len, 20, 1, true), mat);
    m.position.copy(a).addScaledVector(d, 0.5);
    m.quaternion.setFromUnitVectors(new THREE.Vector3(0, 1, 0), d.clone().normalize());
    return m;
  }
  // Chemist's dipole arrow: crossed tail at the positive end, head at the negative end.
  function dipoleArrow(a, b, mat) {
    var g = new THREE.Group(), d = new THREE.Vector3().subVectors(b, a), len = d.length(), u = d.clone().normalize();
    var head = Math.min(0.42, len * 0.4);
    g.add(stick(a, a.clone().addScaledVector(u, len - head), 0.045, mat));
    var cone = new THREE.Mesh(new THREE.ConeGeometry(0.14, head, 24), mat);
    cone.position.copy(a).addScaledVector(u, len - head / 2);
    cone.quaternion.setFromUnitVectors(new THREE.Vector3(0, 1, 0), u); g.add(cone);
    var up = new THREE.Vector3(0, 0, 1), c = a.clone().addScaledVector(u, 0.2);
    g.add(stick(c.clone().addScaledVector(up, -0.2), c.clone().addScaledVector(up, 0.2), 0.045, mat));
    return g;
  }
  var ELEMENT = {
    H: { r: 0.19 }, C: { r: 0.30 },
    N: { r: 0.29, color: "#3d63d6" }, O: { r: 0.28, color: "#d6372e" },
    F: { r: 0.27, color: "#86c440" }, Cl: { r: 0.37, color: "#2f9e55" }, Br: { r: 0.42, color: "#a6492f" },
    I: { r: 0.48, color: "#7b46aa" }, Mg: { r: 0.46, color: "#c98a1b" }
  };

  // Set up the stage: renderer, camera, controls, theme, labels, zoom buttons, render loop.
  // o: { stage, canvas, home:[x,y,z], target:[x,y,z], fov, fovNarrow }
  function stage(o) {
    var renderer;
    try {
      if (!window.THREE) throw new Error("three.js did not load");
      renderer = new THREE.WebGLRenderer({ canvas: o.canvas, antialias: true, alpha: false });
    } catch (err) {
      var n = document.getElementById("nogl"); if (n) n.style.display = "flex";
      var h0 = document.getElementById("hint"); if (h0) h0.style.display = "none";
      return null;
    }
    renderer.setPixelRatio(Math.min(window.devicePixelRatio || 1, 2));
    var scene = new THREE.Scene();
    var camera = new THREE.PerspectiveCamera(o.fov || 32, 4 / 3, 0.1, 200);
    camera.up.set(0, 0, 1);
    var HOME = new THREE.Vector3().fromArray(o.home), TARGET = new THREE.Vector3().fromArray(o.target);
    camera.position.copy(HOME);
    var controls = new THREE.OrbitControls(camera, o.canvas);
    controls.target.copy(TARGET);
    controls.enableZoom = false;   // do not hijack page scrolling inside a course page
    controls.enablePan = false; controls.enableDamping = true; controls.dampingFactor = 0.12; controls.update();
    scene.add(new THREE.HemisphereLight(0xffffff, 0x556066, 0.9));
    var key = new THREE.DirectionalLight(0xffffff, 0.7);
    camera.add(key); key.position.set(-2, 3, 4); scene.add(camera);

    var mats = {
      C: new THREE.MeshStandardMaterial({ roughness: 0.55 }), H: new THREE.MeshStandardMaterial({ roughness: 0.6 }),
      bond: new THREE.MeshStandardMaterial({ roughness: 0.6 }), ink: new THREE.MeshStandardMaterial({ roughness: 0.5 }),
      hb: new THREE.MeshStandardMaterial({ roughness: 0.5, color: 0x2a9d8f })
    };
    var themeHooks = [];
    function applyTheme() {
      renderer.setClearColor(new THREE.Color(css("--stage")), 1);
      mats.C.color.set(css("--atom-c")); mats.H.color.set(css("--atom-h")); mats.bond.color.set(css("--bond")); mats.ink.color.set(css("--ink"));
      themeHooks.forEach(function (f) { f(); });
    }
    applyTheme();
    new MutationObserver(applyTheme).observe(document.documentElement, { attributes: true, attributeFilter: ["data-theme", "class", "style"] });
    if (window.matchMedia) {
      var mq = window.matchMedia("(prefers-color-scheme: dark)");
      if (mq.addEventListener) mq.addEventListener("change", applyTheme); else if (mq.addListener) mq.addListener(applyTheme);
    }
    var elementMats = {};
    function matFor(el) {
      if (el === "C" || el === "H") return mats[el];
      if (!elementMats[el]) elementMats[el] = new THREE.MeshStandardMaterial({ roughness: 0.5, color: (ELEMENT[el] || {}).color || "#888888" });
      return elementMats[el];
    }
    // atoms: [{el, xyz}], bonds: [[i, j], ...]
    function molecule(atoms, bonds) {
      var g = new THREE.Group(), P = atoms.map(function (a) { return new THREE.Vector3().fromArray(a.xyz); });
      atoms.forEach(function (a, i) {
        var m = new THREE.Mesh(new THREE.SphereGeometry((ELEMENT[a.el] || { r: 0.3 }).r, 36, 26), matFor(a.el));
        m.position.copy(P[i]); g.add(m);
      });
      bonds.forEach(function (b) {
        if (b[2] === "hb") {   // hydrogen bond: a dashed line of short thin sticks
          var d = new THREE.Vector3().subVectors(P[b[1]], P[b[0]]), n = Math.max(3, Math.round(d.length() / 0.32));
          for (var s = 0; s < n; s += 2) g.add(stick(P[b[0]].clone().addScaledVector(d, s / n), P[b[0]].clone().addScaledVector(d, Math.min(1, (s + 1) / n)), 0.035, mats.hb));
        } else g.add(stick(P[b[0]], P[b[1]], 0.07, mats.bond));
      });
      g.userData.P = P; return g;
    }

    var labels = [];
    // getPos returns a THREE.Vector3 in world space, or null to hide the label
    function addLabel(getPos, dy) {
      var el = document.createElement("div"); el.className = "atomlabel"; o.stage.appendChild(el);
      var l = { el: el, getPos: getPos, dy: dy || 0 }; labels.push(l); return el;
    }
    var v = new THREE.Vector3();
    function placeLabels() {
      var w = o.stage.clientWidth, h = o.stage.clientHeight;
      labels.forEach(function (l) {
        var p = l.getPos();
        if (!p) { l.el.style.display = "none"; return; }
        l.el.style.display = "";
        v.copy(p).project(camera);
        var x = (v.x * 0.5 + 0.5) * w, y = (-v.y * 0.5 + 0.5) * h + l.dy;
        l.el.style.transform = "translate(-50%,-50%) translate(" + x.toFixed(1) + "px," + y.toFixed(1) + "px)";
      });
    }
    function resize() {
      var w = o.stage.clientWidth, h = o.stage.clientHeight; if (!w || !h) return;
      renderer.setSize(w, h, false); camera.aspect = w / h;
      camera.fov = w / h < 1.15 ? (o.fovNarrow || 40) : (o.fov || 32); camera.updateProjectionMatrix();
    }
    if (window.ResizeObserver) new ResizeObserver(resize).observe(o.stage); else window.addEventListener("resize", resize);
    resize();
    function zoom(f) {
      var d = new THREE.Vector3().subVectors(camera.position, controls.target), len = Math.min(HOME.distanceTo(TARGET) * 2.2, Math.max(HOME.distanceTo(TARGET) * 0.45, d.length() * f));
      camera.position.copy(controls.target).addScaledVector(d.normalize(), len);
    }
    function on(id, fn) { var e = document.getElementById(id); if (e) e.addEventListener("click", fn); }
    on("zin", function () { zoom(0.85); }); on("zout", function () { zoom(1.18); });
    on("reset", function () { camera.position.copy(HOME); controls.target.copy(TARGET); });
    o.canvas.addEventListener("pointerdown", function () { var h1 = document.getElementById("hint"); if (h1) h1.style.display = "none"; }, { once: true });
    (function loop() { controls.update(); placeLabels(); renderer.render(scene, camera); requestAnimationFrame(loop); })();
    return { scene: scene, camera: camera, controls: controls, renderer: renderer, mats: mats, molecule: molecule, addLabel: addLabel,
      onTheme: function (f) { themeHooks.push(f); f(); } };
  }
  return { css: css, bytes: bytes, surface: surface, stick: stick, dipoleArrow: dipoleArrow, stage: stage, ELEMENT: ELEMENT };
})();
