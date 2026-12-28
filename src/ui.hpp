#pragma once
#include "mylineage/progress.hpp"
#include "mylineage/run.hpp"
#include <signal.h>
#include <string_view>

namespace ml::ui {
struct Terminal {
    bool interactive{}, color{}, unicode{}, truecolor{};
    static Terminal detect(int fd) noexcept;
    std::string paint(std::string_view code, std::string_view text) const;
    std::string text(std::string_view en, std::string_view zh) const;
};
struct Meter {
    Phase phase{};
    Progress::Count count{},total{};
    int round{};
    double seconds{};
    bool finished{}, skipped{};
    Score local_mp{-1},improved{};
    std::string line(const Terminal&, int width) const;
};
void help();
void version();
void error(std::string_view message) noexcept;

class Console final : public Progress {
    Terminal term;
    bool quiet, show, active{}, live{}, interrupt_installed{};
    struct sigaction old_interrupt{};
    Meter meter{};
    Clock::time_point start{}, phase_start{}, next_frame{};
    int last_width{};
    void clear() noexcept;
    void draw();
public:
    explicit Console(const Options&);
    Console(const Console&)=delete;
    Console& operator=(const Console&)=delete;
    ~Console();
    Progress* observer() noexcept {return show ? this : nullptr;}
    void begin(Phase,Count total=0,int round=0) noexcept override;
    void update(Count completed) noexcept override;
    void refinement(Score,Score) noexcept override;
    void finish(Phase,Count completed) noexcept override;
    void skip(Phase) noexcept override;
    void info(std::string_view message) const;
    void input(const Data&, int old) const;
    void scores(const Search&) const;
    void warn(std::string_view message) const;
    void done(const Options&,Score final,int splits,int retained,double seconds,Score negative=0) const;
};
} // namespace ml::ui
