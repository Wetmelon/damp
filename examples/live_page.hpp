// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file examples/live_page.hpp
 * @brief Host-only: a scene of animate_3d.hpp that a running program moves, and that a person drives with a gamepad or the keys
 *
 * `serve(port, scene, program)` runs the program in real time at its own period, and serves the scene's page on
 * 127.0.0.1, where nothing but this computer reaches it. On every refresh of the screen the page sends the sticks and
 * gets the bodies' poses at that moment, between the program's last two steps, so it moves smoothly at any refresh rate
 * and shows the program at most a period late. Sockets are Winsock on Windows and POSIX elsewhere.
 *
 * Not part of the embeddable library, and nothing listens until serve() is called: an example calls it for `--live`.
 */

#include <algorithm>
#include <array>
#include <chrono>
#include <csignal>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "animate_3d.hpp"
#include "damp/control.hpp"
#include "damp/kinematics/pose.hpp"
#include "fmt/format.h"
#include "nlohmann/json.hpp"

// clang-format off
#if defined(_WIN32)
#ifndef NOMINMAX
#define NOMINMAX
#endif
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <winsock2.h>
#else
#include <netinet/in.h>
#include <netinet/tcp.h>
#include <sys/select.h>
#include <sys/socket.h>
#include <unistd.h>
#endif
// clang-format on

namespace damp::examples_live {

using json = nlohmann::json;

/** The two sticks of a gamepad, or of the keys: right and away from the person positive, each in [-1, 1]. */
struct Axes {
    double left_x{0};
    double left_y{0};
    double right_x{0};
    double right_y{0};
};

/** Something to press: a button of the page, a key, and a button of the gamepad. */
struct Control {
    std::string label{};
    std::string key{};      ///< The browser's code of the key, such as "KeyR"
    int         button{-1}; ///< In the browser's standard order: 0 to 3 are A, B, X, and Y, 8 is Back, and 9, Start, pauses
};

/** What the page runs. */
struct Program {
    double                                     period{0}; ///< [s], from a step to the next
    std::vector<Control>                       controls{};
    std::function<void(size_t)>                press{};  ///< One of the controls was pressed
    std::function<void(const Axes&)>           step{};   ///< Runs one period
    std::function<std::vector<Pose<double>>()> poses{};  ///< Where each body of the scene is, in the scene's order
    std::function<std::string()>               status{}; ///< What the page says at the bottom
};

/** The port that `--live [--port N]` asks for, or 0 without `--live`. */
[[nodiscard]] inline int live_port(int argc, char** argv, int otherwise) {
    bool live = false;
    int  port = otherwise;
    for (int i = 1; i < argc; ++i) {
        const std::string_view arg = argv[i];
        live = live || arg == "--live";
        if (arg == "--port" && i + 1 < argc) {
            port = std::atoi(argv[i + 1]);
        }
    }
    return live ? port : 0;
}

namespace detail {

#if defined(_WIN32)
using Socket = SOCKET;
inline const Socket  kNoSocket = INVALID_SOCKET;
inline constexpr int kOwnPort = SO_EXCLUSIVEADDRUSE; // SO_REUSEADDR would let a second program take the port as well
inline bool          start_sockets() {
    WSADATA data{};
    return WSAStartup(0x0202, &data) == 0;
}
inline void stop_sockets() { WSACleanup(); }
inline void close_socket(Socket s) { closesocket(s); }
inline int  receive(Socket s, char* to, size_t size) { return ::recv(s, to, static_cast<int>(size), 0); }
inline int  transmit(Socket s, const char* from, size_t size) { return ::send(s, from, static_cast<int>(size), 0); }
#else
using Socket = int;
inline constexpr Socket kNoSocket = -1;
inline constexpr int    kOwnPort = SO_REUSEADDR;                                             // a restart does not wait for the last run's connections
inline bool             start_sockets() { return std::signal(SIGPIPE, SIG_IGN) != SIG_ERR; } // a page that closed is no reason to end
inline void             stop_sockets() {}
inline void             close_socket(Socket s) { ::close(s); }
inline ssize_t          receive(Socket s, char* to, size_t size) { return ::recv(s, to, size, 0); }
inline ssize_t          transmit(Socket s, const char* from, size_t size) { return ::send(s, from, size, 0); }
#endif

inline volatile std::sig_atomic_t stopped = 0;

inline void set_option(Socket s, int level, int name) {
    const int on = 1;
    static_cast<void>(setsockopt(s, level, name, reinterpret_cast<const char*>(&on), sizeof(on)));
}

/** A socket that listens on this computer alone, or kNoSocket. */
inline Socket listen_here(int port) {
    const Socket s = ::socket(AF_INET, SOCK_STREAM, 0);
    if (s == kNoSocket) {
        return s;
    }
    set_option(s, SOL_SOCKET, kOwnPort);
    sockaddr_in here{};
    here.sin_family = AF_INET;
    here.sin_port = htons(static_cast<std::uint16_t>(port));
    here.sin_addr.s_addr = htonl(INADDR_LOOPBACK);
    if (::bind(s, reinterpret_cast<const sockaddr*>(&here), sizeof(here)) != 0 || ::listen(s, 8) != 0) {
        close_socket(s);
        return kNoSocket;
    }
    return s;
}

/** The program in real time: its steps, and the poses between the last two of them. */
class RealTime {
public:
    explicit RealTime(const Program& program) : program_(program), before_(program.poses()), after_(before_) {}

    /** Runs the steps that are due by now, with the sticks as they were last sent. */
    void advance() {
        const auto   now = Clock::now();
        const double since = std::chrono::duration<double>(now - last_).count();
        last_ = now;
        if (!running_) {
            return;
        }
        due_ += damp::min(since, 0.25); // a computer that slept does not catch up
        for (; due_ >= program_.period; due_ -= program_.period) {
            const bool heard = std::chrono::duration<double>(now - heard_).count() < 0.25;
            program_.step(heard ? axes_ : Axes{}); // a page that went quiet lets go of the sticks
            before_ = std::exchange(after_, program_.poses());
            time_ += program_.period;
        }
    }

    /** Takes what the page sent, and returns what it is to show. */
    std::string exchange(const std::string& sent) {
        const json  j = json::parse(sent, nullptr, false);
        const auto  axes = j.is_object() ? j.value("axes", json{}) : json{};
        const auto  pressed = j.is_object() ? j.value("pressed", json{}) : json{};
        const auto  axis = [&axes](size_t i) { return (axes.is_array() && i < axes.size() && axes[i].is_number()) ? damp::clamp(axes[i].get<double>(), -1.0, 1.0) : 0.0; };
        const auto& runs = j.is_object() && j.contains("running") ? j["running"] : json{};
        axes_ = {.left_x = axis(0), .left_y = axis(1), .right_x = axis(2), .right_y = axis(3)};
        running_ = runs.is_boolean() && runs.get<bool>();
        heard_ = last_;
        for (const auto& k : pressed) {
            if (k.is_number_unsigned() && k.get<size_t>() < program_.controls.size()) {
                program_.press(k.get<size_t>());
                before_ = after_ = program_.poses();
            }
        }
        json         poses = json::array();
        const double share = due_ / program_.period;
        for (size_t i = 0; i < after_.size(); ++i) {
            const Vec3<double> a = before_[i].translation;
            const Vec3<double> b = after_[i].translation;
            examples_plot3d::append_pose(poses, {.orientation = Quaternion<double>::slerp(before_[i].orientation, after_[i].orientation, share), .translation = Translation3<double>(a + ((b - a) * share))});
        }
        return json{{"time", time_}, {"status", program_.status()}, {"poses", poses}}.dump();
    }

private:
    using Clock = std::chrono::steady_clock;

    const Program&            program_;
    std::vector<Pose<double>> before_;
    std::vector<Pose<double>> after_;
    Axes                      axes_{};
    bool                      running_{true};
    double                    due_{0};  // [s], of the step under way
    double                    time_{0}; // [s], that the program ran
    Clock::time_point         last_{Clock::now()};
    Clock::time_point         heard_{last_};
};

/** A browser's connection, which stays open from one request to the next. */
struct Client {
    Socket      socket{};
    std::string in{}; ///< What it sent and was not answered yet
    bool        open{true};

    /** Reads what has come: false when the connection is over. */
    bool read() {
        std::array<char, 8192> some{};
        const auto             n = receive(socket, some.data(), some.size());
        if (n <= 0 || in.size() > (1U << 16U)) {
            return false;
        }
        in.append(some.data(), static_cast<size_t>(n));
        return true;
    }

    void answer(const char* status, const char* type, const std::string& body) const {
        const std::string all = fmt::format("HTTP/1.1 {}\r\nContent-Type: {}\r\nContent-Length: {}\r\nCache-Control: no-store\r\n\r\n{}", status, type, body.size(), body);
        for (size_t at = 0; at < all.size();) {
            const auto n = transmit(socket, all.data() + at, all.size() - at);
            if (n <= 0) {
                return; // the next read ends it
            }
            at += static_cast<size_t>(n);
        }
    }

    /** Answers the request that has come in whole, if one has. A page sends its next one after the answer. */
    void serve(const std::string& page, RealTime& program) {
        const size_t end = in.find("\r\n\r\n");
        if (end == std::string::npos) {
            return;
        }
        std::string head = in.substr(0, end); // a header's name is the same in any case
        std::transform(head.begin(), head.end(), head.begin(), [](char c) { return (c >= 'A' && c <= 'Z') ? static_cast<char>(c + ('a' - 'A')) : c; });
        constexpr std::string_view kLength = "\r\ncontent-length:";
        const size_t               at = head.find(kLength);
        const size_t               length = (at != std::string::npos) ? std::strtoul(head.c_str() + at + kLength.size(), nullptr, 10) : 0;
        const size_t               body = end + 4;
        if (in.size() - body < length) {
            return;
        }
        if (in.starts_with("GET / ")) {
            answer("200 OK", "text/html; charset=utf-8", page);
        } else if (in.starts_with("POST /tick ")) {
            answer("200 OK", "application/json", program.exchange(in.substr(body, length)));
        } else {
            answer("404 Not Found", "text/plain", "");
        }
        in.erase(0, body + length);
    }
};

/** The page's half: it reads the sticks, and sets each body where the program says. */
[[nodiscard]] inline std::string page_script(const std::vector<Control>& controls) {
    json list = json::array();
    for (const auto& c : controls) {
        list.push_back({{"label", c.label}, {"key", c.key}, {"button", c.button}});
    }
    return "\n    { // the names here are its own\n      const controls = " + examples_plot3d::json_js_literal(list) + R"(;
      document.getElementById('scrubWrap').style.display = 'none';
      const names = { 0: 'A', 1: 'B', 2: 'X', 3: 'Y', 8: 'Back' };
      const held = new Set(); // the keys that are down
      const down = new Set(); // the gamepad's buttons
      let pressed = [];
      controls.forEach((c, k) => {
        const b = document.createElement('button');
        b.type = 'button';
        b.textContent = c.label + ' (' + c.key.replace('Key', '') + ')';
        b.onclick = () => { pressed.push(k); b.blur(); };
        btnTheme.before(b);
      });
      window.addEventListener('keydown', (e) => {
        held.add(e.code);
        if (e.code.startsWith('Arrow')) e.preventDefault();
        if (!e.repeat) controls.forEach((c, k) => { if (c.key === e.code) pressed.push(k); });
      });
      window.addEventListener('keyup', (e) => held.delete(e.code));
      window.addEventListener('blur', () => held.clear());

      function readSticks() {
        const keys = (minus, plus) => Number(held.has(plus)) - Number(held.has(minus));
        const axes = [keys('KeyA', 'KeyD'), keys('KeyS', 'KeyW'), keys('ArrowLeft', 'ArrowRight'), keys('ArrowDown', 'ArrowUp')];
        const pad = [...navigator.getGamepads()].find((p) => p && p.connected && p.axes.length >= 4);
        document.getElementById('hint').textContent = (pad ? 'Gamepad: Start pauses' + controls.map((c) => ' · ' + names[c.button] + ': ' + c.label).join('') : 'Left stick: W A S D · right stick: the arrows · Space pauses · a gamepad shows up when you press one of its buttons') + ' · drag to orbit, scroll to zoom';
        if (!pad) return axes;
        pad.buttons.forEach((b, i) => {
          if (b.pressed && !down.has(i)) {
            if (i === 9) togglePlayPause();
            controls.forEach((c, k) => { if (c.button === i) pressed.push(k); });
          }
          if (b.pressed) down.add(i); else down.delete(i);
        });
        return axes.map((v, i) => v || (i % 2 ? -pad.axes[i] : pad.axes[i])); // a gamepad's axes read down as positive
      }

      async function exchange() {
        try {
          const sent = JSON.stringify({ axes: readSticks(), running: playing, pressed });
          pressed = [];
          const now = await (await fetch('/tick', { method: 'POST', body: sent })).json();
          groups.forEach((g, k) => {
            g.position.fromArray(now.poses, 7 * k);
            g.quaternion.fromArray(now.poses, 7 * k + 3).normalize();
          });
          document.getElementById('tlabel').textContent = (playing ? 't = ' : 'Paused, t = ') + now.time.toFixed(2) + ' s';
          document.getElementById('caption').textContent = now.status;
          requestAnimationFrame(exchange);
        } catch {
          document.getElementById('caption').textContent = 'The program has stopped. Start it again, and this page goes on.';
          setTimeout(exchange, 500);
        }
      }
      exchange();
    }
)";
}

} // namespace detail

/** Runs the program behind the scene's page at http://127.0.0.1:port until Ctrl+C. Returns 1 when it cannot listen there. */
inline int serve(int port, examples_plot3d::Scene scene, const Program& program) {
    scene.live = detail::page_script(program.controls);
    const std::string page = examples_plot3d::animated_scene_page(scene);
    const auto        listener = (port > 0 && port < 65536 && detail::start_sockets()) ? detail::listen_here(port) : detail::kNoSocket;
    if (listener == detail::kNoSocket) {
        fmt::print("Cannot listen on port {}: give a free one with --port\n", port);
        return 1;
    }
    const auto stop = [](int /*signal*/) { detail::stopped = 1; };
    static_cast<void>(std::signal(SIGINT, stop));
    static_cast<void>(std::signal(SIGTERM, stop));
    fmt::print("Open http://127.0.0.1:{} in a browser. Ctrl+C stops.\n", port);
    static_cast<void>(std::fflush(stdout));

    std::vector<detail::Client> clients{};
    detail::RealTime            machine{program};
    while (detail::stopped == 0) {
        fd_set waiting{};
        FD_ZERO(&waiting);
        FD_SET(listener, &waiting);
        auto last = listener;
        for (const auto& c : clients) {
            FD_SET(c.socket, &waiting);
            last = damp::max(last, c.socket);
        }
        timeval   most{.tv_sec = 0, .tv_usec = 2000};
        const int ready = ::select(static_cast<int>(last) + 1, &waiting, nullptr, nullptr, &most);
        machine.advance();
        if (ready <= 0) {
            continue;
        }
        for (auto& c : clients) {
            if (FD_ISSET(c.socket, &waiting) != 0) {
                c.open = c.read();
                c.serve(page, machine);
            }
        }
        std::erase_if(clients, [](const detail::Client& c) {
            if (!c.open) {
                detail::close_socket(c.socket);
            }
            return !c.open;
        });
        if (FD_ISSET(listener, &waiting) != 0 && clients.size() < 32) {
            const auto s = ::accept(listener, nullptr, nullptr);
            if (s != detail::kNoSocket) {
                detail::set_option(s, IPPROTO_TCP, TCP_NODELAY);
                clients.push_back({.socket = s});
            }
        }
    }
    for (const auto& c : clients) {
        detail::close_socket(c.socket);
    }
    detail::close_socket(listener);
    detail::stop_sockets();
    fmt::print("Stopped.\n");
    return 0;
}

} // namespace damp::examples_live
