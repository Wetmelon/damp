// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file examples/animate_3d.hpp
 * @brief Host-only 3D animation writer using **three.js** + OrbitControls.
 *
 * Plotly scatter3d (WebGL) is fine for static 3D, but continuous restyle while
 * orbiting fights the camera (snap / freeze). three.js updates line buffers
 * independently of OrbitControls, so play + pan/rotate work together.
 *
 * A scene holds lines, solid bodies with a pose per frame, and beads that grow as a tool lays them
 * (write_animated_scene). The page interpolates between the frames on every refresh of the screen, so about
 * 60 frames a second of data play smoothly on a 60 Hz screen and on a faster one.
 *
 * Not part of the embeddable library. CDN three.js (no submodule).
 */

#include <algorithm>
#include <array>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <ios>
#include <string>
#include <utility>
#include <vector>

#include "damp/control.hpp"
#include "damp/kinematics/pose.hpp"
#include "fmt/core.h"
#include "nlohmann/json.hpp"

namespace damp::examples_plot3d {

using json = nlohmann::json;

struct Polyline3 {
    std::vector<double> x;
    std::vector<double> y;
    std::vector<double> z;
};

struct TraceStyle {
    std::string name;
    std::string color{"#1f77b4"}; //!< CSS/hex color for the line
    std::string mode{"lines"};    //!< "lines", "lines+markers", "markers" (markers → points)
    int         line_width{3};    //!< three.js linewidth is often ignored by WebGL; kept for API
    int         marker_size{4};
    /// "solid" or "dot" / "dash" / "longdash" → dashed LineDashedMaterial
    std::string dash{"solid"};
    /// If true, geometry is drawn once and never updated per frame.
    bool static_geometry{false};
};

struct SceneBox {
    std::array<double, 2> x{-1.0, 1.0};
    std::array<double, 2> y{-1.0, 1.0};
    std::array<double, 2> z{-1.0, 1.0};
    double                eye_x{1.55};
    double                eye_y{1.35};
    double                eye_z{1.15};
    double                center_x{0.0};
    double                center_y{0.0};
    double                center_z{0.0};
};

/**
 * @brief Axis-aligned scene + orbit camera from world-space bounds (Z-up)
 *
 * Pads the AABB, puts the OrbitControls target at the box centre, and places
 * the eye on a diagonal so the whole volume fits in a ~50° FOV. Prefer this over
 * hand-picked numbers when paths leave the origin (INS demos, long trajectories).
 */
[[nodiscard]] inline SceneBox fit_scene_box(
    double xmin,
    double xmax,
    double ymin,
    double ymax,
    double zmin,
    double zmax,
    double pad_frac = 0.15
) {
    if (xmax < xmin) {
        std::swap(xmax, xmin);
    }
    if (ymax < ymin) {
        std::swap(ymax, ymin);
    }
    if (zmax < zmin) {
        std::swap(zmax, zmin);
    }
    const double cx = 0.5 * (xmin + xmax);
    const double cy = 0.5 * (ymin + ymax);
    const double cz = 0.5 * (zmin + zmax);
    const double sx = xmax - xmin;
    const double sy = ymax - ymin;
    const double sz = zmax - zmin;
    const double span = std::max({sx, sy, sz, 1.0});
    const double pad = pad_frac * span + 0.5;

    SceneBox b;
    b.x = {xmin - pad, xmax + pad};
    b.y = {ymin - pad, ymax + pad};
    b.z = {zmin - pad, zmax + pad};
    b.center_x = cx;
    b.center_y = cy;
    b.center_z = cz;
    // Distance ~ span / tan(fov/2); 1.7× is comfortable for orbit start.
    const double dist = 1.7 * span;
    b.eye_x = cx + 0.55 * dist;
    b.eye_y = cy - 0.70 * dist;
    b.eye_z = cz + 0.45 * dist;
    return b;
}

/** Ground rectangle on z = 0 covering an XY range (closed loop). */
[[nodiscard]] inline Polyline3 ground_rect(double xmin, double xmax, double ymin, double ymax) {
    return Polyline3{
        {xmin, xmax, xmax, xmin, xmin},
        {ymin, ymin, ymax, ymax, ymin},
        {0.0, 0.0, 0.0, 0.0, 0.0},
    };
}

[[nodiscard]] inline std::string json_js_literal(const json& j) {
    std::string s = j.dump();
    size_t      pos = 0;
    while ((pos = s.find('<', pos)) != std::string::npos) {
        s.replace(pos, 1, "\\u003c");
        pos += 6;
    }
    return s;
}

[[nodiscard]] inline bool is_dashed(const std::string& dash) {
    return dash != "solid" && !dash.empty();
}

/** A box or a cylinder, in the frame of the body it is part of. */
struct Solid {
    enum class Shape { box,
                       cylinder };
    Shape                 shape{Shape::box};
    std::array<double, 3> size{}; ///< A box's along x, y, and z; a cylinder's radius at its bottom and at its top, and its length along z
    Pose<double>          at{};   ///< Its center in the body's frame
    std::string           color{"#888888"};
    bool                  glows{false}; ///< Drawn at its full color, without light or shadow
};

/** Solids that move as one. */
struct Body {
    std::vector<Solid>        solids{};
    std::vector<Pose<double>> track{};   ///< A pose per frame, or one alone for a body that stands still
    std::string               outline{}; ///< A color to draw it in as a ghost: its edges alone, seen through the others
    std::string               name{};    ///< What the legend calls it: left out, it is not there
};

/** What a tool lays down as it moves: a segment between each two points, colored by a value at its end. */
struct Bead {
    double                    width{0};
    double                    height{0};
    double                    start{0}; ///< [s], when the first point is laid
    double                    dt{0};    ///< [s], from each point to the next
    std::vector<Vec3<double>> points{};
    std::vector<double>       values{}; ///< One per point, on the scene's color scale
};

/** Text that floats at a point of the scene. */
struct Label {
    std::string  text{};
    Vec3<double> at{};
};

/** What the page says from a time on, until the next one. */
struct Caption {
    double      from{0}; ///< [s]
    std::string text{};
};

/** One animation: everything but the lines may be left out. */
struct Scene {
    std::string                         title{};
    double                              dt{0};    ///< [s], from each frame to the next: about 1/60
    size_t                              count{0}; ///< Frames
    std::vector<TraceStyle>             styles{}; ///< One per line
    std::vector<std::vector<Polyline3>> lines{};  ///< lines[frame][line]
    std::vector<Body>                   bodies{};
    std::vector<Bead>                   beads{};
    std::string                         scale{};      ///< What the beads' colors show, with its unit
    double                              scale_max{1}; ///< The value of the last color
    std::vector<Label>                  labels{};
    std::vector<Caption>                captions{};
    SceneBox                            box{};  ///< axis-ish extents + initial camera (Z-up scene)
    std::string                         live{}; ///< Script that moves the bodies in place of their tracks (live_page.hpp)
};

/** 0.01 mm, or 1e-5 of a turn: a smaller file. */
[[nodiscard]] inline double round5(double v) { return damp::nearbyint(1e5 * v) / 1e5; }

/** Appends a pose as the page reads it, seven numbers in three.js's order. */
inline void append_pose(json& out, const Pose<double>& p) {
    for (size_t i = 0; i < 3; ++i) {
        out.push_back(round5(p.translation[i]));
    }
    for (const double v : {p.orientation.x(), p.orientation.y(), p.orientation.z(), p.orientation.w()}) {
        out.push_back(round5(v));
    }
}

/** The page that plays the scene in real time: empty for a scene with no frames, or whose lines are not one per style in each. */
[[nodiscard]] inline std::string animated_scene_page(const Scene& scene_in) {
    const auto& styles = scene_in.styles;
    const auto& frames = scene_in.lines;
    const auto& box = scene_in.box;
    if (scene_in.count == 0 || !(scene_in.dt > 0.0) || (!styles.empty() && (frames.size() != scene_in.count || frames[0].size() != styles.size()))) {
        return {};
    }

    const size_t n_tr = styles.size();
    const size_t n_fr = frames.size();

    json bodies = json::array();
    for (const Body& b : scene_in.bodies) {
        json solids = json::array();
        for (const Solid& solid : b.solids) {
            json at = json::array();
            append_pose(at, solid.at);
            solids.push_back({{"box", solid.shape == Solid::Shape::box}, {"size", solid.size}, {"at", at}, {"color", solid.color}, {"glows", solid.glows}});
        }
        json track = json::array();
        for (const auto& pose : b.track) {
            append_pose(track, pose);
        }
        bodies.push_back({{"solids", solids}, {"track", track}, {"outline", b.outline}, {"name", b.name}});
    }
    json beads = json::array();
    for (const Bead& b : scene_in.beads) {
        json points = json::array();
        json values = json::array();
        for (size_t i = 0; i < b.points.size(); ++i) {
            for (size_t a = 0; a < 3; ++a) {
                points.push_back(round5(b.points[i][a]));
            }
            values.push_back(damp::nearbyint(1e3 * b.values[i] / scene_in.scale_max) / 1e3);
        }
        beads.push_back({{"width", b.width}, {"height", b.height}, {"start", b.start}, {"dt", b.dt}, {"points", points}, {"values", values}});
    }
    json labels = json::array();
    for (const Label& l : scene_in.labels) {
        labels.push_back({{"text", l.text}, {"at", {l.at[0], l.at[1], l.at[2]}}});
    }
    json captions = json::array();
    for (const Caption& c : scene_in.captions) {
        captions.push_back({{"from", c.from}, {"text", c.text}});
    }

    // Per-trace metadata + initial geometry; per-frame dynamic xyz only.
    json                traces_meta = json::array();
    json                dyn_idx = json::array();
    std::vector<size_t> dyn_map;
    for (size_t t = 0; t < n_tr; ++t) {
        const auto& st = styles[t];
        const auto& pl = frames[0][t];
        traces_meta.push_back({
            {"name", st.name},
            {"color", st.color},
            {"dashed", is_dashed(st.dash)},
            {"static", st.static_geometry},
            {"markers", st.mode.find("markers") != std::string::npos && st.mode.find("lines") == std::string::npos},
            {"x", pl.x},
            {"y", pl.y},
            {"z", pl.z},
        });
        if (!st.static_geometry) {
            dyn_idx.push_back(t);
            dyn_map.push_back(t);
        }
    }

    json frames_xyz = json::array();
    for (size_t i = 0; i < n_fr; ++i) {
        json one = json::array();
        for (size_t t : dyn_map) {
            const auto& pl = frames[i][t];
            one.push_back({{"x", pl.x}, {"y", pl.y}, {"z", pl.z}});
        }
        frames_xyz.push_back(std::move(one));
    }

    json scene = {
        {"x", json::array({box.x[0], box.x[1]})},
        {"y", json::array({box.y[0], box.y[1]})},
        {"z", json::array({box.z[0], box.z[1]})},
        {"eye", {{"x", box.eye_x}, {"y", box.eye_y}, {"z", box.eye_z}}},
        {"center", {{"x", box.center_x}, {"y", box.center_y}, {"z", box.center_z}}},
    };

    std::string html = std::string(R"(<!doctype html>
<html lang="en">
<head>
  <meta charset="utf-8">
  <meta name="viewport" content="width=device-width, initial-scale=1.0">
  <title>)") + scene_in.title
                     + R"(</title>
  <style>
    :root, [data-theme="light"] {
      --bg: #f4f4f5;
      --fg: #18181b;
      --muted: #52525b;
      --btn-bg: #fff;
      --btn-border: #d4d4d8;
      --btn-hover: #f4f4f5;
      --legend-bg: rgba(255, 255, 255, 0.88);
      --clear: 0xf4f4f5;
      --grid-a: 0xaaaaaa;
      --grid-b: 0xcccccc;
    }
    [data-theme="dark"] {
      --bg: #111113;
      --fg: #e4e4e7;
      --muted: #a1a1aa;
      --btn-bg: #27272a;
      --btn-border: #52525b;
      --btn-hover: #3f3f46;
      --legend-bg: rgba(0, 0, 0, 0.62);
      --clear: 0x111113;
      --grid-a: 0x333333;
      --grid-b: 0x222222;
    }
    html, body {
      margin: 0; height: 100%; overflow: hidden;
      background: var(--bg); color: var(--fg);
      font-family: system-ui, sans-serif;
    }
    #bar {
      position: absolute; z-index: 10; top: 8px; left: 12px; right: 12px;
      display: flex; flex-wrap: wrap; gap: 10px; align-items: center;
      pointer-events: none;
    }
    #bar > * { pointer-events: auto; }
    #bar button {
      cursor: pointer; padding: 6px 14px; border-radius: 4px;
      border: 1px solid var(--btn-border); background: var(--btn-bg); color: var(--fg);
    }
    #bar button:hover { background: var(--btn-hover); }
    #tlabel { font-size: 13px; min-width: 7em; font-variant-numeric: tabular-nums; }
    #caption { position: absolute; z-index: 10; left: 12px; bottom: 44px; font-size: 16px; pointer-events: none; }
    @media (max-width: 900px) { #hint { display: none; } }
    .label { position: absolute; z-index: 5; font-size: 14px; font-weight: 600; pointer-events: none; transform: translate(-50%, -100%); white-space: nowrap; }
    #scale b { display: block; height: 10px; margin: 4px 0 2px; border-radius: 2px; }
    #scale span { display: flex; justify-content: space-between; }
    #hint { font-size: 12px; color: var(--muted); }
    #scrubWrap {
      position: absolute; z-index: 10; left: 12px; right: 12px; bottom: 8px;
      height: 28px; display: flex; align-items: center; gap: 10px;
      pointer-events: none;
    }
    #scrubWrap > * { pointer-events: auto; }
    #scrub { flex: 1; height: 28px; cursor: pointer; }
    #c { display: block; width: 100%; height: 100%; }
    #legend {
      position: absolute; z-index: 10; top: 48px; right: 12px;
      background: var(--legend-bg); padding: 8px 10px; border-radius: 6px;
      font-size: 12px; max-width: 220px; pointer-events: none;
      border: 1px solid var(--btn-border);
    }
    #legend div { margin: 2px 0; display: flex; align-items: center; gap: 6px; }
    #legend i { width: 18px; height: 0; border-top-width: 3px; border-top-style: solid; display: inline-block; }
  </style>
  <script type="importmap">
  {
    "imports": {
      "three": "https://unpkg.com/three@0.160.0/build/three.module.js",
      "three/addons/": "https://unpkg.com/three@0.160.0/examples/jsm/",
      "mp4-muxer": "https://unpkg.com/mp4-muxer@5.2.1/build/mp4-muxer.mjs"
    }
  }
  </script>
</head>
<body>
  <div id="bar">
    <button type="button" id="btnPlay">Play</button>
    <button type="button" id="btnPause">Pause</button>
    <button type="button" id="btnRecord" title="Plays once from the start, and saves the picture as a video">Record</button>
    <button type="button" id="btnTheme" title="Theme: system / light / dark">Theme: system</button>
    <span id="tlabel">t = 0.00 s</span>
    <span id="hint">Space = play/pause · left-drag orbit · right-drag pan · scroll zoom</span>
  </div>
  <div id="legend"></div>
  <div id="caption"></div>
  <canvas id="c"></canvas>
  <div id="scrubWrap">
    <input type="range" id="scrub" min="0" max="0" value="0" step="1" aria-label="Time" />
  </div>
  <script type="module">
    import * as THREE from 'three';
    import { OrbitControls } from 'three/addons/controls/OrbitControls.js';

    const traces = )" + json_js_literal(traces_meta)
                     + R"(;
    const framesXyz = )"
                     + json_js_literal(frames_xyz) + R"(;
    const dynIdx = )" + json_js_literal(dyn_idx)
                     + R"(;
    const bodies = )"
                     + json_js_literal(bodies) + R"(;
    const beads = )" + json_js_literal(beads)
                     + R"(;
    const scale = )" + json_js_literal({{"text", scene_in.scale}, {"max", scene_in.scale_max}})
                     + R"(;
    const labels = )"
                     + json_js_literal(labels) + R"(;
    const captions = )"
                     + json_js_literal(captions) + R"(;
    const dtSec = )" + json(scene_in.dt).dump()
                     + R"(;
    const sceneBox = )"
                     + json_js_literal(scene) + R"(;
    const nFrames = )"
                     + std::to_string(scene_in.count)
                     + R"(;
    const live = )" + (scene_in.live.empty() ? "false" : "true")
                     + R"(;

    const canvas = document.getElementById('c');
    const scrub = document.getElementById('scrub');
    const btnTheme = document.getElementById('btnTheme');
    scrub.max = Math.max(0, nFrames - 1);

    // Theme: system (default) → light → dark → system …
    const THEME_KEY = 'damp-anim-3d-theme';
    let themePref = 'system'; // system | light | dark
    try { themePref = localStorage.getItem(THEME_KEY) || themePref; } catch { /* a page in a sandbox has no storage */ }
    let gridHelper = null;

    function resolvedTheme() {
      if (themePref === 'light' || themePref === 'dark') return themePref;
      return window.matchMedia('(prefers-color-scheme: dark)').matches ? 'dark' : 'light';
    }

    function themeLabel() {
      return 'Theme: ' + themePref;
    }

    function cssClearColor() {
      // Match --clear hex tokens above (0xrrggbb as numbers in CSS vars is awkward;
      // hard-code the same pair used in :root / [data-theme=dark]).
      return resolvedTheme() === 'dark' ? 0x111113 : 0xf4f4f5;
    }

    function applyTheme() {
      const r = resolvedTheme();
      document.documentElement.setAttribute('data-theme', r);
      btnTheme.textContent = themeLabel();
      if (renderer) {
        renderer.setClearColor(cssClearColor(), 1);
      }
      if (gridHelper) {
        scene3.remove(gridHelper);
        gridHelper.geometry.dispose();
        gridHelper.material.dispose?.();
        // GridHelper has materials array
        if (Array.isArray(gridHelper.material)) {
          gridHelper.material.forEach((m) => m.dispose && m.dispose());
        }
        gridHelper = makeGrid();
        scene3.add(gridHelper);
      }
    }

    // Z-up scene (ENU / NED-friendly), not three.js default Y-up.
    const renderer = new THREE.WebGLRenderer({ canvas, antialias: true });
    renderer.setPixelRatio(Math.min(window.devicePixelRatio || 1, 2));

    const scene3 = new THREE.Scene();
    const spanX = Math.abs(sceneBox.x[1] - sceneBox.x[0]);
    const spanY = Math.abs(sceneBox.y[1] - sceneBox.y[0]);
    const spanZ = Math.abs(sceneBox.z[1] - sceneBox.z[0]);
    const span = Math.max(spanX, spanY, spanZ, 1);
    // Near/far scale with the scene so long INS paths stay pickable (not clipped,
    // not stuck with a near plane that eats the vehicle when zoomed in).
    const camera = new THREE.PerspectiveCamera(50, 1, Math.max(span * 1e-4, 0.01), span * 80);
    camera.up.set(0, 0, 1);
    camera.position.set(sceneBox.eye.x, sceneBox.eye.y, sceneBox.eye.z);

    const controls = new OrbitControls(camera, canvas);
    controls.target.set(sceneBox.center.x, sceneBox.center.y, sceneBox.center.z);
    controls.maxDistance = span * 40;
    controls.enableDamping = true;
    controls.dampingFactor = 0.08;
    controls.screenSpacePanning = true;
    controls.update();

    // The sky, and a sun whose shadows cover the scene
    scene3.add(new THREE.HemisphereLight(0xffffff, 0x8a8a92, 1.6));
    const mid = [(sceneBox.x[0] + sceneBox.x[1]) / 2, (sceneBox.y[0] + sceneBox.y[1]) / 2, (sceneBox.z[0] + sceneBox.z[1]) / 2];
    if (bodies.length > 0) {
      const across = Math.hypot(spanX, spanY, spanZ) / 2;
      const sun = new THREE.DirectionalLight(0xffffff, 2.2);
      const seen = camera.position.clone().sub(controls.target).setZ(0).normalize(); // it shines over the viewer's left shoulder
      sun.position.set(mid[0] + (seen.x + 0.7 * seen.y) * across, mid[1] + (seen.y - 0.7 * seen.x) * across, mid[2] + 2.0 * across);
      sun.target.position.set(mid[0], mid[1], mid[2]);
      sun.castShadow = true;
      sun.shadow.mapSize.set(2048, 2048);
      sun.shadow.normalBias = 0.002 * across;
      Object.assign(sun.shadow.camera, { left: -across, right: across, top: across, bottom: -across, near: 0.5 * across, far: 4 * across });
      scene3.add(sun, sun.target);
      renderer.shadowMap.enabled = true;
      renderer.shadowMap.type = THREE.PCFSoftShadowMap;
      const ground = new THREE.Mesh(new THREE.PlaneGeometry(20 * across, 20 * across), new THREE.ShadowMaterial({ opacity: 0.25 }));
      ground.position.set(mid[0], mid[1], sceneBox.z[0]);
      ground.receiveShadow = true;
      scene3.add(ground);
    }

    function makeGrid() {
      const gx0 = sceneBox.x[0], gx1 = sceneBox.x[1];
      const gy0 = sceneBox.y[0], gy1 = sceneBox.y[1];
      const dark = resolvedTheme() === 'dark';
      const grid = new THREE.GridHelper(
        Math.max(gx1 - gx0, gy1 - gy0), 10,
        dark ? 0x444444 : 0x999999,
        dark ? 0x2a2a2a : 0xcccccc
      );
      grid.rotation.x = Math.PI / 2; // lie in XY (Z-up)
      grid.position.z = sceneBox.z[0];
      return grid;
    }

    applyTheme();

    function flatPositions(x, y, z) {
      const n = Math.min(x.length, y.length, z.length);
      const arr = new Float32Array(n * 3);
      for (let i = 0; i < n; i++) {
        arr[i * 3] = x[i];
        arr[i * 3 + 1] = y[i];
        arr[i * 3 + 2] = z[i];
      }
      return arr;
    }

    function makeObject(tr) {
      const pos = flatPositions(tr.x, tr.y, tr.z);
      const geo = new THREE.BufferGeometry();
      geo.setAttribute('position', new THREE.BufferAttribute(pos, 3));
      if (tr.markers) {
        const mat = new THREE.PointsMaterial({ color: tr.color, size: 0.06, sizeAttenuation: true });
        return new THREE.Points(geo, mat);
      }
      const mat = tr.dashed
        ? new THREE.LineDashedMaterial({ color: tr.color, dashSize: 0.06, gapSize: 0.04, linewidth: 2 })
        : new THREE.LineBasicMaterial({ color: tr.color });
      const line = new THREE.Line(geo, mat);
      if (tr.dashed) {
        line.computeLineDistances();
      }
      return line;
    }

    // A line between the frames a and b, at the share w of the way. One that grows from a to b shows a.
    function setLine(obj, a, b, w) {
      const n = Math.min(a.x.length, a.y.length, a.z.length);
      if (b.x.length !== n) b = a;
      let attr = obj.geometry.getAttribute('position');
      if (!attr || attr.count !== n) {
        attr = new THREE.BufferAttribute(new Float32Array(n * 3), 3);
        obj.geometry.setAttribute('position', attr);
      }
      for (let i = 0; i < n; i++) {
        attr.array[i * 3] = a.x[i] + w * (b.x[i] - a.x[i]);
        attr.array[i * 3 + 1] = a.y[i] + w * (b.y[i] - a.y[i]);
        attr.array[i * 3 + 2] = a.z[i] + w * (b.z[i] - a.z[i]);
      }
      attr.needsUpdate = true;
      if (obj.material.isLineDashedMaterial) {
        obj.computeLineDistances();
      }
    }

    const objects = traces.map(makeObject);
    objects.forEach((o) => { o.frustumCulled = false; scene3.add(o); });

    // A body: its solids in a group, which its track moves
    const groups = bodies.map((body) => {
      const group = new THREE.Group();
      body.solids.forEach((s) => {
        // three.js's cylinder stands along y
        const geo = s.box ? new THREE.BoxGeometry(...s.size) : new THREE.CylinderGeometry(s.size[1], s.size[0], s.size[2], 40).rotateX(Math.PI / 2);
        if (body.outline) {
          const edges = new THREE.LineSegments(new THREE.EdgesGeometry(geo, 30), new THREE.LineBasicMaterial({ color: body.outline, depthTest: false, transparent: true }));
          edges.position.fromArray(s.at);
          edges.quaternion.fromArray(s.at, 3);
          edges.renderOrder = 1;
          group.add(edges);
          return;
        }
        const mesh = new THREE.Mesh(geo, s.glows ? new THREE.MeshBasicMaterial({ color: s.color }) : new THREE.MeshStandardMaterial({ color: s.color, roughness: 0.55, metalness: 0.15 }));
        mesh.position.fromArray(s.at);
        mesh.quaternion.fromArray(s.at, 3);
        mesh.castShadow = mesh.receiveShadow = !s.glows;
        group.add(mesh);
      });
      group.position.fromArray(body.track);
      group.quaternion.fromArray(body.track, 3);
      scene3.add(group);
      return group;
    });
    const pa = new THREE.Vector3(), pb = new THREE.Vector3(), qa = new THREE.Quaternion(), qb = new THREE.Quaternion();
    function setBody(group, track, i, j, w) {
      if (track.length <= 7) return;
      group.position.lerpVectors(pa.fromArray(track, 7 * i), pb.fromArray(track, 7 * j), w);
      group.quaternion.slerpQuaternions(qa.fromArray(track, 7 * i + 3).normalize(), qb.fromArray(track, 7 * j + 3).normalize(), w);
    }

    // A bead: one instance of a short rod per segment, and only those laid so far are drawn
    const ramp = ['#dfe7ee', '#f2a541', '#a3122a'].map((c) => new THREE.Color(c));
    const rampColor = (v) => (v < 0.5 ? ramp[0].clone().lerp(ramp[1], 2 * v) : ramp[1].clone().lerp(ramp[2], 2 * Math.min(v, 1) - 1));
    const laid = beads.map((bead) => {
      const n = bead.values.length - 1;
      const rod = new THREE.InstancedMesh(new THREE.CylinderGeometry(0.5, 0.5, 1, 8).rotateZ(-Math.PI / 2), new THREE.MeshStandardMaterial({ roughness: 0.6 }), Math.max(n, 1));
      const m = new THREE.Matrix4(), along = new THREE.Vector3(), side = new THREE.Vector3(), up = new THREE.Vector3();
      for (let i = 0; i < n; i++) {
        pa.fromArray(bead.points, 3 * i);
        pb.fromArray(bead.points, 3 * (i + 1));
        along.subVectors(pb, pa);
        const length = along.length();
        if (length > 0) along.divideScalar(length); else along.set(1, 0, 0);
        side.set(0, 0, 1).cross(along).normalize();
        up.crossVectors(along, side);
        m.makeBasis(along.multiplyScalar(length + 0.25 * bead.width), side.multiplyScalar(bead.width), up.multiplyScalar(bead.height));
        m.setPosition(pa.add(pb).multiplyScalar(0.5));
        rod.setMatrixAt(i, m);
        rod.setColorAt(i, rampColor(bead.values[i + 1]));
      }
      rod.castShadow = rod.receiveShadow = true;
      rod.frustumCulled = false;
      scene3.add(rod);
      return rod;
    });

    const tags = labels.map((l) => {
      const div = document.createElement('div');
      div.className = 'label';
      div.textContent = l.text;
      document.body.appendChild(div);
      return div;
    });
    function placeLabels() {
      labels.forEach((l, k) => {
        pa.fromArray(l.at).project(camera);
        tags[k].style.left = (pa.x + 1) * 50 + '%';
        tags[k].style.top = (1 - pa.y) * 50 + '%';
        tags[k].hidden = pa.z > 1;
      });
    }

    // Legend
    const leg = document.getElementById('legend');
    const named = traces.concat(bodies.filter((b) => b.name).map((b) => ({ name: b.name, color: b.outline || b.solids[0].color })));
    named.forEach((tr, k) => {
      if (named.findIndex((other) => other.name === tr.name) < k) return; // a second one of one name
      const row = document.createElement('div');
      const i = document.createElement('i');
      i.style.borderTopColor = tr.color;
      i.style.borderTopStyle = tr.dashed ? 'dashed' : 'solid';
      row.appendChild(i);
      row.appendChild(document.createTextNode(tr.name));
      leg.appendChild(row);
    });
    if (beads.length > 0) {
      const row = document.createElement('div');
      row.id = 'scale';
      row.style.display = 'block';
      row.append(scale.text, document.createElement('b'), document.createElement('span'));
      row.children[0].style.background = 'linear-gradient(to right,' + ramp.map((c) => '#' + c.getHexString()).join(',') + ')';
      row.children[1].append(...['0', String(scale.max)].map((t) => { const e = document.createElement('i'); e.style.cssText = 'all:unset'; e.textContent = t; return e; }));
      leg.appendChild(row);
    }
    leg.hidden = leg.childElementCount === 0;

    gridHelper = makeGrid();
    scene3.add(gridHelper);

    btnTheme.onclick = function () {
      switch (themePref) {
        case 'system': themePref = 'light'; break;
        case 'light':  themePref = 'dark'; break;
        default:       themePref = 'system'; break;
      }
      try { localStorage.setItem(THEME_KEY, themePref); } catch { /* not kept */ }
      applyTheme();
    };
    window.matchMedia('(prefers-color-scheme: dark)').addEventListener('change', function () {
      if (themePref === 'system') applyTheme();
    });

    // Time is continuous: the page shows the scene where it is at each refresh, between two frames
    const tEnd = (nFrames - 1) * dtSec;
    let time = 0;
    let playing = false;
    let lastWall = 0;

    function show(t) {
      time = Math.min(Math.max(t, 0), tEnd);
      const f = time / dtSec;
      const i = Math.min(Math.floor(f), nFrames - 1);
      const j = Math.min(i + 1, nFrames - 1);
      const w = f - i;
      for (let k = 0; k < dynIdx.length; k++) {
        setLine(objects[dynIdx[k]], framesXyz[i][k], framesXyz[j][k], w);
      }
      groups.forEach((g, k) => setBody(g, bodies[k].track, i, j, w));
      laid.forEach((rod, k) => {
        rod.count = Math.min(Math.max(Math.floor((time - beads[k].start) / beads[k].dt), 0), beads[k].values.length - 1);
      });
      const said = captions.filter((c) => c.from <= time).pop();
      document.getElementById('caption').textContent = said ? said.text : '';
      document.getElementById('tlabel').textContent = 't = ' + time.toFixed(2) + ' s';
      if (document.activeElement !== scrub || playing) {
        scrub.value = String(i);
      }
    }

    function pause() {
      playing = false;
    }

    function play() {
      if (playing || (nFrames < 2 && !live)) return;
      playing = true;
      lastWall = performance.now();
    }

    function togglePlayPause() {
      if (playing) pause();
      else play();
    }

    function resize() {
      const w = canvas.clientWidth || window.innerWidth;
      const h = canvas.clientHeight || window.innerHeight;
      renderer.setSize(w, h, false);
      camera.aspect = w / Math.max(h, 1);
      camera.updateProjectionMatrix();
    }
    window.addEventListener('resize', resize);
    resize();

    document.getElementById('btnPlay').onclick = play;
    document.getElementById('btnPause').onclick = pause;
    window.addEventListener('keydown', (e) => {
      if (e.code !== 'Space' && e.key !== ' ') return;
      if (e.target && (e.target.tagName === 'INPUT' || e.target.tagName === 'TEXTAREA')) return;
      e.preventDefault();
      togglePlayPause();
    });
    scrub.addEventListener('input', () => {
      pause();
      show((Number(scrub.value) || 0) * dtSec);
    });

    // A recording is the 3D view with the page's text drawn over it, on a canvas of its own. The browser encodes it, one
    // frame for each 1/60 s of the animation however long it takes, so it drops none on a busy computer.
    const btnRecord = document.getElementById('btnRecord');
    const film = document.createElement('canvas');
    const kFilmRate = 60;
    let filming = null;
    btnRecord.hidden = !window.VideoEncoder;

    function drawFilm() {
      const g = film.getContext('2d');
      const k = film.width / canvas.clientWidth;
      g.setTransform(1, 0, 0, 1, 0, 0);
      g.drawImage(canvas, 0, 0, film.width, film.height);
      g.setTransform(k, 0, 0, k, 0, 0);
      const box = (e) => e.getBoundingClientRect();
      if (!leg.hidden) {
        const r = box(leg);
        g.fillStyle = getComputedStyle(leg).backgroundColor;
        g.fillRect(r.left, r.top, r.width, r.height);
        for (const line of leg.querySelectorAll('div:not(#scale) > i')) {
          const l = box(line);
          g.strokeStyle = line.style.borderTopColor;
          g.lineWidth = 3;
          g.setLineDash(line.style.borderTopStyle === 'dashed' ? [5, 3] : []);
          g.beginPath();
          g.moveTo(l.left, l.top + 1.5);
          g.lineTo(l.right, l.top + 1.5);
          g.stroke();
        }
        const bar = leg.querySelector('#scale b');
        if (bar) {
          const b = box(bar);
          g.fillStyle = g.createLinearGradient(b.left, 0, b.right, 0);
          ramp.forEach((c, i) => g.fillStyle.addColorStop(i / (ramp.length - 1), '#' + c.getHexString()));
          g.fillRect(b.left, b.top, b.width, b.height);
        }
      }
      // Word by word, where the page has each, so that a line that wraps there wraps here
      g.textBaseline = 'middle';
      const range = document.createRange();
      for (const root of [leg, document.getElementById('caption'), ...tags]) {
        const texts = document.createTreeWalker(root, NodeFilter.SHOW_TEXT);
        while (!root.hidden && texts.nextNode()) {
          const style = getComputedStyle(texts.currentNode.parentElement);
          g.font = style.font;
          g.fillStyle = style.color;
          for (const word of texts.currentNode.data.matchAll(/\S+/g)) {
            range.setStart(texts.currentNode, word.index);
            range.setEnd(texts.currentNode, word.index + word[0].length);
            const r = box(range);
            g.fillText(word[0], r.left, r.top + r.height / 2);
          }
        }
      }
    }

    async function record() {
      // No larger than full HD, and of an even size, as H.264 has to be
      const k = Math.min(window.devicePixelRatio || 1, 1920 / canvas.clientWidth, 1080 / canvas.clientHeight);
      const width = film.width = 2 * Math.floor(canvas.clientWidth * k / 2);
      const height = film.height = 2 * Math.floor(canvas.clientHeight * k / 2);
      // Under 10 MB where the length is known, so that it goes in a comment on GitHub
      const config = { codec: 'avc1.64002A', width, height, framerate: kFilmRate, bitrate: Math.round(live ? 8e6 : Math.min(8e6, 72e6 / tEnd)), avc: { format: 'avc' } };
      const { Muxer, ArrayBufferTarget } = await import('mp4-muxer');
      const file = new Muxer({ target: new ArrayBufferTarget(), video: { codec: 'avc', width, height, frameRate: kFilmRate }, fastStart: 'in-memory' });
      const encoder = new VideoEncoder({ output: (chunk, meta) => file.addVideoChunk(chunk, meta), error: (e) => { btnRecord.textContent = 'Record'; filming = null; console.error(e); } });
      encoder.configure(config);
      if (!live) {
        pause();
        show(0);
      }
      // The first frame alone: an encoder can take seconds to start, which a live machine would not wait for
      renderer.render(scene3, camera);
      addFrame(encoder, 0);
      await encoder.flush();
      if (!live) show(1 / kFilmRate);
      filming = { encoder, file, frames: 1, started: performance.now() };
      btnRecord.textContent = 'Stop and save';
    }

    function addFrame(encoder, k) {
      drawFilm();
      const frame = new VideoFrame(film, { timestamp: Math.round(k * 1e6 / kFilmRate), duration: Math.round(1e6 / kFilmRate) });
      encoder.encode(frame, { keyFrame: k % (2 * kFilmRate) === 0 });
      frame.close();
    }

    /** After each refresh: adds the picture, and moves the animation on by a frame. A live one goes on by itself. */
    function filmFrame(now) {
      const { encoder, started } = filming;
      if (encoder.encodeQueueSize > 4) return; // it catches up first
      const k = live ? 1 + Math.floor((now - started) * 0.001 * kFilmRate) : filming.frames;
      if (k < filming.frames) return;
      addFrame(encoder, k);
      filming.frames = k + 1;
      if (live) return;
      if (filming.frames > tEnd * kFilmRate) saveFilm();
      else show(filming.frames / kFilmRate);
    }

    async function saveFilm() {
      const { encoder, file } = filming;
      filming = null;
      btnRecord.textContent = 'Saving';
      await encoder.flush();
      encoder.close();
      file.finalize();
      const save = document.createElement('a');
      save.href = URL.createObjectURL(new Blob([file.target.buffer], { type: 'video/mp4' }));
      save.download = document.title.replace(/\W+/g, '_') + '.mp4';
      save.click();
      setTimeout(() => URL.revokeObjectURL(save.href), 60000);
      play();
      btnRecord.textContent = 'Record';
    }

    btnRecord.onclick = () => {
      if (filming) saveFilm();
      else if (btnRecord.textContent === 'Record') {
        btnRecord.textContent = 'Starting';
        record().catch((e) => { btnRecord.textContent = 'Record'; console.error(e); });
      }
    };

    show(0);
    if (live || !window.matchMedia('(prefers-reduced-motion: reduce)').matches) play();

    function loop(now) {
      if (playing && !live && !filming) {
        const next = time + Math.max(now - lastWall, 0) * 0.001;
        lastWall = now;
        show(next > tEnd ? 0 : next); // and again from the start
      }
      controls.update();
      renderer.render(scene3, camera);
      placeLabels();
      if (filming) filmFrame(now);
      requestAnimationFrame(loop);
    }
    requestAnimationFrame(loop);
)" + scene_in.live + R"(
  </script>
</body>
</html>
)";
    return html;
}

/** Writes a page that plays the scene in real time, e.g. to plots/foo.html. */
inline void write_animated_scene(const std::filesystem::path& path, const Scene& scene) {
    const std::string html = animated_scene_page(scene);
    if (html.empty()) {
        return;
    }
    if (!path.parent_path().empty()) {
        std::filesystem::create_directories(path.parent_path());
    }
    std::ofstream out(path, std::ios::binary | std::ios::trunc);
    out << html;
}

/**
 * Writes an animation of lines alone.
 *
 * @param path    e.g. plots/foo.html
 * @param styles  one style per trace
 * @param frames  frames[t][trace] = polyline
 * @param dt_s    the time from each frame to the next, for real-time play
 * @param title   page title
 * @param box     axis-ish extents + initial camera (Z-up scene)
 */
inline void write_animated_scatter3d(
    const std::filesystem::path&               path,
    const std::vector<TraceStyle>&             styles,
    const std::vector<std::vector<Polyline3>>& frames,
    double                                     dt_s,
    const std::string&                         title,
    const SceneBox&                            box = {}
) {
    if (!styles.empty()) {
        write_animated_scene(path, {.title = title, .dt = dt_s, .count = frames.size(), .styles = styles, .lines = frames, .box = box});
    }
}

/** Body-axis triad at a pose (body → parent via pose). */
[[nodiscard]] inline std::array<Polyline3, 3>
body_axes(const damp::Pose<double>& pose, double len) {
    std::array<Polyline3, 3> ax{};
    const damp::Vec3<double> p0 = static_cast<const damp::Vec3<double>&>(pose.translation);
    for (int a = 0; a < 3; ++a) {
        damp::Vec3<double> e{};
        e[static_cast<size_t>(a)] = len;
        const damp::Vec3<double> p1 = pose.transform_point(e);
        ax[static_cast<size_t>(a)] = Polyline3{{p0[0], p1[0]}, {p0[1], p1[1]}, {p0[2], p1[2]}};
    }
    return ax;
}

[[nodiscard]] inline std::array<Polyline3, 3>
body_axes_at(const damp::Quaternion<double>& q, const damp::Vec3<double>& origin, double len) {
    damp::Pose<double> pose;
    pose.orientation = q;
    pose.translation = damp::Translation3<double>(origin);
    return body_axes(pose, len);
}

[[nodiscard]] inline std::array<Polyline3, 3> world_axes(double len) {
    return {
        Polyline3{{0.0, len}, {0.0, 0.0}, {0.0, 0.0}},
        Polyline3{{0.0, 0.0}, {0.0, len}, {0.0, 0.0}},
        Polyline3{{0.0, 0.0}, {0.0, 0.0}, {0.0, len}},
    };
}

} // namespace damp::examples_plot3d
