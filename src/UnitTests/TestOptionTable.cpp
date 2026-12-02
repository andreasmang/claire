/*************************************************************************
 *  Copyright (c) 2026.
 *  All rights reserved.
 *  This file is part of the CLAIRE library.
 *
 *  CLAIRE is free software: you can redistribute it and/or modify
 *  it under the terms of the GNU General Public License as published by
 *  the Free Software Foundation, either version 2 of the License, or
 *  (at your option) any later version.
 *
 *  CLAIRE is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with CLAIRE. If not, see <http://www.gnu.org/licenses/>.
 ************************************************************************/

// Unit test of OptionTable. It needs no PETSc, MPI or CUDA:
//   make test-options      (or: c++ -std=c++14 -Iinclude src/OptionTable.cpp src/UnitTests/TestOptionTable.cpp)

#include <cstdio>
#include <fstream>
#include <iostream>
#include <sstream>
#include "OptionTable.hpp"

using reg::OptionTable;
using reg::OptionError;

namespace {

int g_checks = 0, g_failures = 0;

void Check(bool ok, const std::string& what) {
    ++g_checks;
    if (!ok) { ++g_failures; std::cout << "  [FAIL] " << what << std::endl; }
}

// expects Parse to throw an OptionError whose message contains text
void CheckError(OptionTable& t, const std::vector<std::string>& args, const std::string& text,
                const std::string& valid = "") {
    std::string what = "error for";
    for (const auto& a : args) what += " " + a;
    try {
        t.Parse(args);
        Check(false, what + ": no error");
    } catch (const OptionError& e) {
        bool ok = std::string(e.what()).find(text) != std::string::npos
                  && (valid.empty() || e.Valid().find(valid) != std::string::npos);
        Check(ok, what + ": got '" + e.what() + "' (valid: '" + e.Valid() + "')");
    }
}

struct Settings {
    int nt = 4;
    long nx[3] = {32, 32, 32};
    float beta = 0.01f;
    double tol = 5e-2;
    unsigned int nthreads = 1;
    std::string out;
    std::vector<std::string> images;
    bool flag = false;
    int norm = 0;
    int iporder = 3;
    int action = 0;
    int verbosity = 0;
    int saved = 0;     // bits: 1 velocity, 2 jacobian
    bool smooth = true;
    std::string labels;
    std::string command;
};

void Register(OptionTable& t, Settings& s, bool commands = false) {
    t.About("a program to test the option table");
    t.Epilog("See the manual.");
    if (commands) {
        t.Example("prog forward --time-steps 2", "solve a test problem");
        t.Example("prog forward --labels 1,2", "", "forward");
        t.CommandTitle("<test>", "unit tests", true);
        t.Command({"regularization", "regularization operators", [&s]() { s.command = "reg"; }, {"reg"}, {"-reg"}});
        t.Command({"forward", "forward solver", [&s]() { s.command = "forward"; }, {}, {"-forward"}});
    }
    t.Section("grid");
    t.Int("--time-steps", &s.nt, "number of time steps").AtLeast(1).Deprecated("-nt").Common();
    t.Grid("--grid-size", "<int>x<int>x<int>", "grid size", {1, 3},
           [&s](const std::vector<long>& v) { for (int i = 0; i < 3; ++i) s.nx[i] = v.size() == 1 ? v[0] : v[i]; },
           [&s]() { return std::to_string(s.nx[0]) + "x" + std::to_string(s.nx[1]) + "x" + std::to_string(s.nx[2]); })
        .Deprecated("-nx");
    t.Section("solver");
    t.Real("--beta", &s.beta, "regularization parameter").AtLeast(0).Deprecated("-beta").Common();
    t.Real("--newton-rtol", &s.tol, "relative gradient tolerance; a long help text that does not fit on one line and "
           "has to be wrapped at the width of the help").Deprecated("-opttol");
    t.Int("--threads", &s.nthreads, "number of threads").SettingIfGiven();
    t.Int("--interp-order", &s.iporder, "interpolation order").OneOf({1, 3});
    t.Choice("--regularization", "regularization norm", {
        {"h1-seminorm", "H1-seminorm", [&s]() { s.norm = 1; }, {"h1s", "h1sn"}},
        {"h2-seminorm", "H2-seminorm", [&s]() { s.norm = 2; }, {"h2s"}},
    }).Default("h1-seminorm").Deprecated("-regnorm").Common();
    t.Section("input/output");
    t.String("--output", &s.out, "output path", "<path>").Short("-o").Alias("--out").Deprecated("-x");
    t.Value("--template", "<file>", "template image (repeat for several components)",
            [&s](const std::string& v) { s.images.push_back(v); }).Short("-t");
    t.ChoiceList("--save", "what to write", {
        {"velocity", "velocity field", [&s]() { s.saved |= 1; }, {}},
        {"jacobian", "det(grad(y))", [&s]() { s.saved |= 2; }, {"detdefgrad"}},
    }, [&s]() { s.saved = 0; });
    t.Flag("--flag", &s.flag, "a flag");
    t.Flag("--no-smooth", [&s]() { s.smooth = false; }, "no smoothing").Negatable([&s]() { s.smooth = true; });
    t.String("--labels", &s.labels, "labels (forward only)", "<l1,...>").UsedBy({"forward"});
    // old forms
    t.Legacy("-mtc", [](const OptionTable::LegacyReader& next) {
        const long n = OptionTable::ParseLong("-mtc", next());
        OptionTable::LegacyForm f;
        for (long k = 0; k < n; ++k) { f.tokens.push_back("--template"); f.tokens.push_back(next()); }
        return f;
    });
    t.NoEffect("-lowmem");
    t.NoEffect("-ffttol", 1, "the FFT threshold is not used");
    t.Removed("--old-scheme", 1, "always spectral");
    if (commands) {
        t.Legacy("-regjac", [](const OptionTable::LegacyReader&) {
            return OptionTable::LegacyForm{{"regularization", "--save", "jacobian"}, "", ""};
        });
    }
    t.Flag("--act", [&s]() { s.action++; }, "an action");
    t.Counter("--verbose", &s.verbosity, 2, "more output (repeat for more)").Short("-v");
}

std::string WriteFile(const std::string& name, const std::string& text) {
    std::ofstream f(name);
    f << text;
    return name;
}

}  // namespace

int main() {
    // values, --name=value, short names, aliases, flags, actions, counters, lists
    {
        Settings s; OptionTable t; Register(t, s);
        auto st = t.Parse({"--time-steps", "8", "--beta=1e-3", "--grid-size", "64x32x16", "--out", "/tmp/out",
                           "-t", "a.nii", "--template=b.nii", "--flag", "--act", "--act", "--regularization", "h1sn",
                           "--newton-rtol", "-1e-2", "--threads", "4", "-v", "-v", "-v", "--save", "velocity,detdefgrad"});
        Check(st == OptionTable::Status::Run, "status Run");
        Check(s.nt == 8 && s.beta == 1e-3f && s.tol == -1e-2 && s.nthreads == 4u, "numbers (incl. --name=value, negative value)");
        Check(s.nx[0] == 64 && s.nx[1] == 32 && s.nx[2] == 16, "grid 64x32x16");
        Check(s.out == "/tmp/out" && s.images.size() == 2 && s.images[1] == "b.nii", "long alias, short name, repeated option");
        Check(s.flag && s.action == 2 && s.norm == 1, "flag, action, choice alias");
        Check(s.verbosity == 2, "counter stops at max");
        Check(s.saved == 3, "list option with alias");
        Check(t.Given("--time-steps") && t.Given("-o") && !t.Given("--interp-order"), "Given");
        Check(t.DeprecatedUsed().empty(), "no deprecated names used");
    }
    // old names: accepted, reported once, with the new name
    {
        Settings s; OptionTable t; Register(t, s);
        t.Parse({"-nt", "6", "-x", "out", "-regnorm", "h2s", "-nt", "7"});
        Check(s.nt == 7 && s.out == "out" && s.norm == 2, "deprecated names work");
        const auto& d = t.DeprecatedUsed();
        Check(d.size() == 3 && d[0].name == "-nt" && d[0].use == "--time-steps" && d[1].use == "--output",
              "deprecated names reported once, with the new name");
    }
    // '--' ends the options
    {
        Settings s; OptionTable t; Register(t, s);
        CheckError(t, {"--", "--time-steps"}, "unexpected argument: --time-steps");
    }
    // errors
    {
        Settings s; OptionTable t; Register(t, s);
        CheckError(t, {"--time-steps"}, "option --time-steps needs a value");
        CheckError(t, {"--time-steps", "abc"}, "--time-steps expects an integer, got 'abc'");
        CheckError(t, {"--time-steps=4x"}, "expects an integer");
        CheckError(t, {"--beta", "abc"}, "--beta expects a number");
        CheckError(t, {"-nt", "0"}, "--time-steps must be at least 1");
        CheckError(t, {"--beta", "-1"}, "--beta must be at least 0");
        CheckError(t, {"--interp-order", "2"}, "not supported: 2", "1, 3");
        CheckError(t, {"--threads", "-2"}, "out of range");
        CheckError(t, {"--regularization", "h9"}, "invalid value for --regularization: h9", "h1-seminorm (or h1s, h1sn)");
        CheckError(t, {"--save", "velocity,"}, "invalid value for --save: (empty)", "velocity, jacobian");
        CheckError(t, {"--grid-size", "32xa"}, "positive integers separated by 'x'");
        CheckError(t, {"--grid-size", "32x32"}, "--grid-size expects <int>x<int>x<int>");
        CheckError(t, {"--flag=1"}, "option --flag does not take a value");
        CheckError(t, {"--grid-sise", "32"}, "unknown option: --grid-sise (did you mean --grid-size?)");
        CheckError(t, {"-grid-size", "32"}, "(did you mean --grid-size?)");
        CheckError(t, {"--zzzzzz"}, "unknown option: --zzzzzz");
        CheckError(t, {"foo"}, "unexpected argument: foo");
        CheckError(t, {"--config"}, "--config needs a value");
        CheckError(t, {"--config", "/nonexistent/claire.cfg"}, "cannot read config file");
    }
    // commands
    {
        Settings s; OptionTable t; Register(t, s, true);
        t.Parse({"--time-steps", "2", "reg", "--beta", "0.5"});
        Check(s.command == "reg" && t.SelectedCommand() == "regularization" && s.nt == 2, "command alias anywhere");
        Settings s2; OptionTable t2; Register(t2, s2, true);
        t2.Parse({"-reg"});
        Check(s2.command == "reg" && t2.DeprecatedUsed().size() == 1 && t2.DeprecatedUsed()[0].use == "regularization",
              "old flag selects the command");
        Settings s3; OptionTable t3; Register(t3, s3, true);
        CheckError(t3, {"--beta", "1"}, "no test given", "regularization, forward");
        Settings s4; OptionTable t4; Register(t4, s4, true);
        CheckError(t4, {"foo"}, "unknown test: foo", "regularization, forward");
        CheckError(t4, {"regularizaton"}, "unknown test: regularizaton (did you mean regularization?)");
        Settings s5; OptionTable t5; Register(t5, s5, true);
        CheckError(t5, {"forward", "regularization"}, "already given");
        Settings s6; OptionTable t6; Register(t6, s6, true);
        CheckError(t6, {"-forward", "-reg"}, "only one test can be given");
    }
    // help, --version, --print-config
    {
        Settings s; OptionTable t; Register(t, s, true);
        Check(t.Parse({"--time-steps", "2", "--help", "--nosuchoption"}) == OptionTable::Status::Help, "--help stops parsing");
        Check(t.Parse({"-h"}) == OptionTable::Status::Help && t.Parse({"-advanced"}) == OptionTable::Status::HelpAll,
              "-h, old -advanced");
        Check(t.Parse({"--version"}) == OptionTable::Status::Version, "--version");
        Check(t.Parse({"forward", "--print-config", "--time-steps", "3"}) == OptionTable::Status::PrintConfig && s.nt == 3,
              "--print-config");
        std::ostringstream brief, all;
        Settings s3; OptionTable t3; Register(t3, s3, true);   // no command selected
        t3.PrintHelp(brief, "prog", false);
        t3.PrintHelp(all, "prog", true);
        Check(brief.str().find("prog - a program to test the option table\n\nUsage: prog <test> [options]\n")
              != std::string::npos, "about and usage line with command");
        Check(brief.str().find("\nUnit tests:\n  regularization") != std::string::npos
              && brief.str().find("[also: reg]") != std::string::npos, "commands listed");
        Check(brief.str().find("--time-steps <int>") != std::string::npos && brief.str().find("--newton-rtol") == std::string::npos,
              "brief help shows only common options");
        Check(brief.str().find("common options (3 of 15); --help-all") != std::string::npos
              && all.str().find("--help-all shows all of them") == std::string::npos, "number of options shown");
        Check(all.str().find("--newton-rtol <dbl>") != std::string::npos, "full help shows all options");
        Check(all.str().find("\n  -o, --output <path>") != std::string::npos, "short name shown");
        Check(all.str().find("\nGrid:\n") != std::string::npos && all.str().find("\nHelp and config files:\n") != std::string::npos,
              "section headings");
        for (size_t width : {60, 80, 100}) {
            std::ostringstream os;
            t3.PrintHelp(os, "prog", true, width);
            std::istringstream lines(os.str());
            std::string line;
            size_t wide = 0;
            while (std::getline(lines, line)) if (line.size() > width) ++wide;
            Check(wide == 0, "help lines fit the width " + std::to_string(width) + " (" + std::to_string(wide) + " wider)");
        }
        Check(all.str().find("--grid-size <int>x<int>x<int>\n" + std::string(32, ' ') + "grid size") != std::string::npos,
              "wide option: help text on the next line");
        Check(all.str().find("[default: 0.05]") != std::string::npos, "default read from the variable");
        Check(all.str().find("\n" + std::string(10, ' ') + "h1-seminorm" + std::string(11, ' ')
                             + "H1-seminorm [also: h1s, h1sn] [default]\n") != std::string::npos, "choices listed");
        Check(brief.str().find("H1-seminorm [default]\n") != std::string::npos, "aliases of values in the full help only");
        Check(all.str().find("[old name: -x]") != std::string::npos && brief.str().find("[old name:") == std::string::npos,
              "old names in the full help only");
        Check(all.str().find("output path [also: --out] [old name: -x]") != std::string::npos, "other long names shown");
        Check(brief.str().find("\x1b[") == std::string::npos, "no escape codes without color");
        std::ostringstream colored;
        t3.PrintHelp(colored, "prog", false, 80, true);
        Check(colored.str().find("\x1b[1;4mGrid:\x1b[0m\n      \x1b[1m--time-steps\x1b[0m <int>" + std::string(8, ' ')
                                 + "number") != std::string::npos, "bold headings and names, aligned as without color");
        // examples: in the help without a command, or in that of their command; long ones are wrapped
        Check(brief.str().find("\nExample:\n  # solve a test problem\n  prog forward --time-steps 2\n") != std::string::npos
              && brief.str().find("--labels 1,2") == std::string::npos, "example of the program");
        std::ostringstream narrow;
        t3.PrintHelp(narrow, "prog", false, 24);
        Check(narrow.str().find("  prog forward \\\n      --time-steps 2\n") != std::string::npos,
              "long example wrapped before an option");
        Check(brief.str().find("\nSee the manual.\n") != std::string::npos, "epilog at the end");
    }
    // config files: comments, quotes, position (later options override), nesting, old names
    {
        std::string inner = WriteFile("claire-test-inner.cfg", "--beta 0.5\n");
        std::string cfg = WriteFile("claire-test.cfg",
                                    "# comment line\n-nt 6   # old name, trailing comment\n--output \"/path with space\"\n"
                                    "--config claire-test-inner.cfg\n--regularization h2s\n");
        Settings s; OptionTable t; Register(t, s);
        t.Parse({"--time-steps", "2", "--config", cfg, "--regularization", "h1s"});
        Check(s.nt == 6, "config overrides earlier options");
        Check(s.norm == 1, "later options override the config file");
        Check(s.out == "/path with space", "quoted value");
        Check(s.beta == 0.5f, "nested config file");
        Check(t.DeprecatedUsed().size() == 1, "old name in a config file reported");
        WriteFile("claire-test-bad.cfg", "--output \"unterminated\n");
        CheckError(t, {"--config", "claire-test-bad.cfg"}, "unmatched");
        WriteFile("claire-test-bad.cfg", "--time-steps 0\n");
        CheckError(t, {"--config", cfg, "--config", "claire-test-bad.cfg"}, "(in config file 'claire-test-bad.cfg')");
        WriteFile("claire-test-bad.cfg", "--config claire-test-inner.cfg\n");
        WriteFile("claire-test-inner.cfg", "--beta x\n");
        CheckError(t, {"--config", "claire-test-bad.cfg"}, "got 'x' (in config file 'claire-test-inner.cfg')");
        std::remove("claire-test-inner.cfg"); std::remove("claire-test.cfg"); std::remove("claire-test-bad.cfg");
    }
    // settings record: written with the new names, reads back to the same values
    {
        Settings s; OptionTable t; Register(t, s);
        t.Parse({"-nt", "7", "--beta", "0.01", "-o", "/a b", "-t", "x.nii", "--flag", "--regularization", "h2s",
                 "--grid-size", "40", "-v", "--save", "jacobian"});
        std::ostringstream os;
        t.PrintSettings(os);
        Check(os.str().find("--beta 0.01\n") != std::string::npos, "float printed as 0.01");
        Check(os.str().find("--time-steps 7\n") != std::string::npos && os.str().find("-nt") == std::string::npos,
              "new names in the settings");
        Check(os.str().find("--regularization h2-seminorm\n") != std::string::npos && os.str().find("--flag\n") != std::string::npos
              && os.str().find("--save jacobian\n") != std::string::npos && os.str().find("--verbose") == std::string::npos,
              "choice, flag and list in the settings; counter not");
        Check(os.str().find("--threads") == std::string::npos, "option marked SettingIfGiven not listed if not given");
        WriteFile("claire-test-settings.cfg", os.str());
        Settings r; OptionTable u; Register(u, r);
        u.Parse({"--config", "claire-test-settings.cfg"});
        std::remove("claire-test-settings.cfg");
        Check(r.nt == 7 && r.beta == s.beta && r.out == "/a b" && r.images == s.images && r.flag && r.norm == 2
              && r.nx[1] == 40 && r.saved == 2, "settings read back");
    }
    // settings record with a command: the command is written and read back
    {
        Settings s; OptionTable t; Register(t, s, true);
        t.Parse({"reg", "--threads", "4"});
        std::ostringstream os;
        t.PrintSettings(os);
        Check(os.str().find("\nregularization\n") != std::string::npos && os.str().find("--threads 4\n") != std::string::npos,
              "command and given SettingIfGiven option in the settings");
        WriteFile("claire-test-command.cfg", os.str());
        Settings r; OptionTable u; Register(u, r, true);
        u.Parse({"--config", "claire-test-command.cfg"});
        Check(u.SelectedCommand() == "regularization" && r.nthreads == 4, "command read from a config file");
        Settings r2; OptionTable u2; Register(u2, r2, true);
        CheckError(u2, {"forward", "--config", "claire-test-command.cfg"}, "already given");
        std::remove("claire-test-command.cfg");
    }
    // negation of flags: --no-<flag>, and --<flag> for a flag named --no-<flag>
    {
        Settings s; OptionTable t; Register(t, s);
        t.Parse({"--flag", "--no-flag", "--no-smooth"});
        Check(!s.flag && !s.smooth, "--no-flag turns a flag off; action flag");
        t.Parse({"--smooth"});
        Check(s.smooth, "--smooth negates --no-smooth");
        std::ostringstream os;
        t.PrintSettings(os);
        Check(os.str().find("--smooth\n") != std::string::npos && os.str().find("flag") == std::string::npos,
              "negated action flag in the settings; flag at its default not written");
        CheckError(t, {"--no-beta", "1"}, "unknown option: --no-beta");
    }
    // list options: "none" clears the list
    {
        Settings s; OptionTable t; Register(t, s);
        t.Parse({"--save", "velocity,jacobian", "--save", "none", "--save", "jacobian"});
        std::ostringstream os;
        t.PrintSettings(os);
        Check(s.saved == 2 && os.str().find("--save jacobian\n") != std::string::npos
              && os.str().find("velocity") == std::string::npos, "--save none clears the list");
    }
    // old forms: translated, reported with the new form; options without effect
    {
        Settings s; OptionTable t; Register(t, s);
        t.Parse({"-mtc", "2", "a.nii", "b.nii", "-lowmem", "-ffttol", "1e-3", "--time-steps", "3"});
        const auto& d = t.DeprecatedUsed();
        Check(s.images.size() == 2 && s.images[1] == "b.nii" && s.nt == 3, "old form with several values");
        Check(d.size() == 3 && d[0].use == "--template a.nii --template b.nii" && d[1].use.empty()
              && d[2].note == "the FFT threshold is not used", "old forms reported (new form, no effect, note)");
        CheckError(t, {"-mtc", "2", "a.nii"}, "option -mtc needs a value");
        Settings s3; OptionTable t3; Register(t3, s3);
        t3.Parse({"--old-scheme", "finite", "--old-scheme=mixed", "--time-steps", "5"});
        const auto& d3 = t3.DeprecatedUsed();
        Check(s3.nt == 5 && d3.size() == 1 && d3[0].name == "--old-scheme" && d3[0].use.empty()
              && d3[0].note == "always spectral", "removed option accepted with its value (also --name=value; reported once)");
        CheckError(t3, {"--old-scheme"}, "option --old-scheme needs a value");
        Settings s2; OptionTable t2; Register(t2, s2, true);
        t2.Parse({"-regjac", "--save", "velocity", "regularization"});
        Check(t2.SelectedCommand() == "regularization" && s2.saved == 3, "old form that selects a command (given again)");
    }
    // old -config: the file is read after the command line; --config: later options win
    {
        std::string cfg = WriteFile("claire-test-old.cfg", "--time-steps 6\n");
        Settings s; OptionTable t; Register(t, s);
        t.Parse({"-config", cfg, "--time-steps", "2"});
        Check(s.nt == 6 && t.DeprecatedUsed().size() == 1 && t.DeprecatedUsed()[0].use == "--config",
              "old -config: the file overrides the command line");
        Settings s2; OptionTable t2; Register(t2, s2);
        t2.Parse({"--config", cfg, "--time-steps", "2"});
        Check(s2.nt == 2, "--config: options after it override the file");
        CheckError(t2, {"-config", "/nonexistent/claire.cfg"}, "cannot read config file");
        std::remove("claire-test-old.cfg");
    }
    // options used by some commands only
    {
        Settings s; OptionTable t; Register(t, s, true);
        t.Parse({"regularization", "--labels", "1,2", "--beta", "1"});
        Check(t.Unused().size() == 1 && t.Unused()[0] == "--labels", "option not used by the command reported");
        std::ostringstream os;
        t.PrintHelp(os, "prog", true);
        Check(os.str().find("prog regularization - regularization operators\n\nUsage: prog regularization [options]\n")
              != std::string::npos
              && os.str().find("--labels") == std::string::npos && os.str().find("--beta") != std::string::npos,
              "help of a command shows its options");
        std::ostringstream forward;
        Settings s3; OptionTable t3; Register(t3, s3, true);
        t3.Parse({"forward"});
        t3.PrintHelp(forward, "prog", false);
        Check(forward.str().find("      --labels <l1,...>") != std::string::npos
              && forward.str().find("--newton-rtol") == std::string::npos,
              "help of a command: the common options and those only some commands use");
        Check(forward.str().find("prog forward --labels 1,2") != std::string::npos
              && forward.str().find("# solve a test problem") == std::string::npos, "examples of a command");
        Settings s2; OptionTable t2; Register(t2, s2, true);
        t2.Parse({"forward", "--labels", "1,2"});
        Check(t2.Unused().empty(), "option used by the command");
    }
    // real numbers separated by 'x'
    {
        auto v = OptionTable::ParseRealGrid("--sigma", "1.5x2x0");
        Check(v.size() == 3 && v[0] == 1.5 && v[2] == 0, "real grid 1.5x2x0");
        bool failed = false;
        try { OptionTable::ParseRealGrid("--sigma", "1.5xa"); } catch (const OptionError&) { failed = true; }
        Check(failed, "real grid with a non-number rejected");
    }
    // programming errors are caught at registration
    {
        Settings s; OptionTable t; Register(t, s, true);
        int n = 0;
        auto rejected = [&n](std::function<void()> f) { try { f(); } catch (const std::logic_error&) { ++n; } };
        rejected([&]() { t.Int("--time-steps", &s.nt, "again"); });
        rejected([&]() { t.Flag("--help", &s.flag, "reserved"); });
        rejected([&]() { t.Flag("-single", &s.flag, "long names need --"); });
        rejected([&]() { t.Flag("--Upper", &s.flag, "lower case only"); });
        rejected([&]() { t.Flag("--ok", &s.flag, "short").Short("-ab"); });
        rejected([&]() { t.Flag("--ok2", &s.flag, "deprecated").Deprecated("-nt"); });
        rejected([&]() { t.Flag("--ok3", &s.flag, "command flag").Deprecated("-reg"); });
        rejected([&]() { t.Flag("--ok4", &s.flag, "old form").Deprecated("-mtc"); });
        rejected([&]() { t.Flag("--flag", &s.flag, "negation taken"); });
        rejected([&]() { t.Flag("--no-flag", &s.flag, "negation of --flag"); });
        rejected([&]() { t.NoEffect("--two-dashes"); });
        rejected([&]() { t.Removed("-one-dash"); });
        rejected([&]() { t.Removed("--time-steps"); });
        Check(n == 13, "duplicate, reserved and malformed names rejected (" + std::to_string(n) + " of 13)");
    }

    std::cout << "option table test: " << g_checks << " checks, " << g_failures << " failed" << std::endl;
    return g_failures == 0 ? 0 : 1;
}
