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

#ifndef _OPTIONTABLE_HPP_
#define _OPTIONTABLE_HPP_

// Command line options, defined once: each option is registered with its names, type,
// help text and the code that stores its value. The table parses the command line and
// config files, checks values, and generates the help and a record of the settings.
// It does not depend on PETSc, MPI or CUDA (see UnitTests/TestOptionTable.cpp).
//
// Conventions (GNU):
//  - long names: --grid-size 64 or --grid-size=64; optional one-letter short names: -o out/
//  - flags take no value; values may start with '-' (negative numbers); a flag --name can be
//    turned off with --no-name (and a flag --no-name with --name), e.g. a flag set in a config file
//  - '--' ends the options
//  - old (single-dash) names can be registered as deprecated aliases; they are accepted and
//    reported by DeprecatedUsed(), so that the program can print a warning; old forms that are
//    not a simple rename (several values, a value that selects another option, ...) are
//    translated to new tokens (Legacy); old options without effect are accepted (NoEffect)
//  - an optional command (subcommand) is the first argument that is not an option, e.g.
//    claire-test regularization --grid-size 64 (a config file may also give it)
//  - built in: -h/--help (common options), --help-all (all options), --version,
//    --config <file> (options from a file; '#' starts a comment; options given after
//    --config override those in the file), --print-config (settings in config file format);
//    the old -config <file> keeps its old rule: the file is read after the command line, so it
//    overrides it
//  - options can be limited to some commands (UsedBy); Unused() lists the options given that
//    the selected command does not use, and the help of a command shows only its options
//  - exit codes used by the programs: 0 success, 1 runtime failure, 2 invalid command line
//    (OptionError), 3 solver did not converge

#include <cstdlib>
#include <functional>
#include <iomanip>
#include <limits>
#include <map>
#include <memory>
#include <ostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

namespace reg {

/*! invalid command line or config file; Valid() lists the valid values (may be empty) */
class OptionError : public std::runtime_error {
 public:
    explicit OptionError(const std::string& msg, const std::string& valid = "")
        : std::runtime_error(msg), m_Valid(valid) {}
    const std::string& Valid() const { return m_Valid; }
 private:
    std::string m_Valid;
};

/*! the program should stop with the given exit code (e.g., after printing the help) */
class OptionExit : public std::exception {
 public:
    explicit OptionExit(int code) : m_Code(code) {}
    int Code() const { return m_Code; }
    const char* what() const noexcept override { return "option exit"; }
 private:
    int m_Code;
};

/*! exit codes of the CLAIRE programs */
const int kExitOk = 0;              // success
const int kExitRuntimeError = 1;    // failure while running
const int kExitUsage = 2;           // invalid command line or config file
const int kExitNotConverged = 3;    // the solver did not converge

class OptionTable {
 public:
    /*! result of Parse */
    enum class Status { Run, Help, HelpAll, PrintConfig, Version };

    /*! one value of a choice option, e.g., "h1-seminorm" for --regularization */
    struct ChoiceValue {
        std::string value;
        std::string help;
        std::function<void()> set;
        std::vector<std::string> aliases;
    };

    /*! an old name or form that was used: its new name or form ("use"; empty if the old option
     *  has no effect) and an optional note */
    struct OldName {
        std::string name;
        std::string use;
        std::string note;
    };

    /*! the new form of an old option (see Legacy): the tokens are parsed in its place */
    struct LegacyForm {
        std::vector<std::string> tokens;
        std::string use;    // shown in the warning (default: the tokens)
        std::string note;
    };
    /*! returns the next value of an old option (error if there is none) */
    using LegacyReader = std::function<std::string()>;

    /*! a command (subcommand), e.g. "regularization" for claire-test */
    struct CommandInfo {
        std::string name;
        std::string help;
        std::function<void()> select;
        std::vector<std::string> aliases;   // e.g. "reg"
        std::vector<std::string> legacy;    // old flags that selected it, e.g. "-reg" (deprecated)
    };

    class Option {
     public:
        /*! show in the brief help (--help); all options are shown by --help-all */
        Option& Common() { m_Common = true; return *this; }
        /*! one-letter short name, e.g. "-o" */
        Option& Short(const std::string& name);
        /*! another long name */
        Option& Alias(const std::string& name);
        /*! old name, still accepted (reported by DeprecatedUsed) */
        Option& Deprecated(const std::string& name);
        /*! numeric options: smallest/largest valid value */
        Option& AtLeast(double lo) { m_HasLo = true; m_Lo = lo; return *this; }
        Option& AtMost(double hi) { m_HasHi = true; m_Hi = hi; return *this; }
        /*! numeric options: the only valid values */
        Option& OneOf(const std::vector<double>& values) { m_Allowed = values; return *this; }
        /*! text shown as the default in the help (overrides the value read at registration) */
        Option& Default(const std::string& text) { m_Default = text; return *this; }
        /*! flags with an action: the negation (--no-<name>, or --<name> for a flag named
         *  --no-<name>) calls off (flags with a bool target get it automatically) */
        Option& Negatable(std::function<void()> off);
        /*! the commands that use the option (default: all) */
        Option& UsedBy(const std::vector<std::string>& commands) { m_UsedBy = commands; return *this; }
        /*! PrintSettings lists the option only if it was given (for settings that depend on
         *  the run, e.g., the number of MPI tasks, so that a config file can be reused) */
        Option& SettingIfGiven() { m_SettingIfGiven = true; return *this; }

     private:
        friend class OptionTable;
        OptionTable* m_Table = nullptr;
        std::string m_Name;                        // long name, e.g. --grid-size
        std::string m_Short;                       // e.g. -o
        std::vector<std::string> m_Aliases;        // other long names
        std::vector<std::string> m_Deprecated;     // old names
        std::string m_Arg;                         // e.g. "<int>"; empty for flags
        std::string m_Help;                        // '\n' starts a continuation line
        size_t m_Section = 0;
        bool m_Common = false;
        bool m_Given = false;
        bool m_InSettings = true;                  // listed by PrintSettings
        bool m_SettingIfGiven = false;             // ... only if given
        std::vector<std::string> m_GivenValues;    // raw values, in the order given
        std::function<void(const std::string&)> m_Set;
        std::function<std::string()> m_Get;        // current value; empty if none
        std::string m_Default;                     // shown in the help
        std::vector<ChoiceValue> m_Choices;
        bool m_IsChoice = false;
        bool m_HasLo = false, m_HasHi = false;
        double m_Lo = 0, m_Hi = 0;
        std::vector<double> m_Allowed;
        std::string m_NegName;                     // negation of a flag (--no-...); empty if none
        std::function<void()> m_Off;               // called by the negation
        int m_State = 0;                           // flags: 1 given, -1 negation given, 0 neither
        bool m_DefaultOn = false;                  // flags with a bool target: value at registration
        std::vector<std::string> m_UsedBy;         // commands that use the option (empty: all)
        void CheckNumber(double v, const std::string& name, const std::string& raw) const;
    };

    OptionTable();
    OptionTable(const OptionTable&) = delete;
    OptionTable& operator=(const OptionTable&) = delete;

    /*! start a new section of the help; options registered afterwards belong to it */
    void Section(const std::string& title);

    /*! --name sets *target to true */
    Option& Flag(const std::string& name, bool* target, const std::string& help);
    /*! --name calls action */
    Option& Flag(const std::string& name, std::function<void()> action, const std::string& help);
    /*! each --name (e.g. -v -v) adds one to *target, up to max */
    Option& Counter(const std::string& name, int* target, int max, const std::string& help);

    /*! --name <int>; T is any integer type */
    template <typename T>
    Option& Int(const std::string& name, T* target, const std::string& help) {
        static_assert(std::is_integral<T>::value, "Int needs an integer type");
        Option& o = this->Add(name, "<int>", help);
        o.m_Set = [&o, target](const std::string& v) {
            long x = ParseLong(o.m_Name, v);
            o.CheckNumber(static_cast<double>(x), o.m_Name, v);
            const bool toosmall = x < 0 && static_cast<long long>(x)
                                  < static_cast<long long>(std::numeric_limits<T>::min());
            const bool toolarge = x > 0 && static_cast<unsigned long long>(x)
                                  > static_cast<unsigned long long>(std::numeric_limits<T>::max());
            if (toosmall || toolarge) {
                throw OptionError("value of " + o.m_Name + " out of range: " + v);
            }
            *target = static_cast<T>(x);
        };
        o.m_Get = [target]() { return std::to_string(static_cast<long>(*target)); };
        o.m_Default = o.m_Get();
        return o;
    }

    /*! --name <dbl>; T is float or double */
    template <typename T>
    Option& Real(const std::string& name, T* target, const std::string& help) {
        static_assert(std::is_floating_point<T>::value, "Real needs a floating point type");
        Option& o = this->Add(name, "<dbl>", help);
        o.m_Set = [&o, target](const std::string& v) {
            double x = ParseDouble(o.m_Name, v);
            o.CheckNumber(x, o.m_Name, v);
            *target = static_cast<T>(x);
        };
        // shortest text that reads back to the same value of T (0.01 instead of 0.00999999978)
        o.m_Get = [target]() {
            std::string s;
            for (int p = 6; p <= std::numeric_limits<T>::max_digits10; ++p) {
                s = FormatReal(static_cast<double>(*target), p);
                if (static_cast<T>(std::strtod(s.c_str(), nullptr)) == *target) break;
            }
            return s;
        };
        o.m_Default = FormatReal(static_cast<double>(*target), 6);
        return o;
    }

    /*! --name <arg> stores the value in *target */
    Option& String(const std::string& name, std::string* target, const std::string& help,
                   const std::string& arg = "<file>");

    /*! --name <arg> with custom code; get (optional) returns the current value */
    Option& Value(const std::string& name, const std::string& arg, const std::string& help,
                  std::function<void(const std::string&)> set,
                  std::function<std::string()> get = nullptr);

    /*! --name <type>, where <type> is one of values */
    Option& Choice(const std::string& name, const std::string& help, std::vector<ChoiceValue> values);

    /*! --name <a,b,...>: comma separated values, each one of values (may be repeated; adds to
     *  the list); if clear is given, the value "none" calls it and empties the list */
    Option& ChoiceList(const std::string& name, const std::string& help, std::vector<ChoiceValue> values,
                       std::function<void()> clear = nullptr);

    /*! --name <int>x<int>x...: positive integers separated by 'x'; counts lists how many are
     *  allowed (e.g., {1, 3}) */
    Option& Grid(const std::string& name, const std::string& arg, const std::string& help,
                 const std::vector<size_t>& counts,
                 std::function<void(const std::vector<long>&)> set,
                 std::function<std::string()> get = nullptr);

    /*! old option (single dash) that is not a simple rename: when it is given, translate reads its
     *  values with next() and returns the new form, which is parsed in its place and reported by
     *  DeprecatedUsed(); translate may also set values directly (then give LegacyForm::use) */
    void Legacy(const std::string& oldname, std::function<LegacyForm(const LegacyReader& next)> translate);
    /*! old option without effect: accepted with its values and reported by DeprecatedUsed()
     *  (with an empty "use") */
    void NoEffect(const std::string& oldname, int nvalues = 0, const std::string& note = "");
    /*! removed option (two dashes): accepted with its values (also --name=value), so that old
     *  command lines and config files still work, and reported by DeprecatedUsed() as without
     *  effect; not listed in the help */
    void Removed(const std::string& name, int nvalues = 0, const std::string& note = "");

    /*! register a command; the first argument that is not an option selects it.
     *  title names the commands in the help, e.g. "<test>" */
    void Command(const CommandInfo& command);
    void CommandTitle(const std::string& metavar, const std::string& title, bool required);

    /*! text of the help: About is a line on what the program does ("<program> - <text>");
     *  UsageLine replaces the usage line ("<program> [<command>] [options]") by one or several
     *  lines (the arguments after the program name); Example adds an example command line with
     *  a comment above it (may be empty), shown in the help of command (empty: in the help
     *  without a command); Epilog is printed at the end (lines are not wrapped, e.g. links) */
    void About(const std::string& text) { m_About = text; }
    void UsageLine(const std::string& args) { m_UsageLines.push_back(args); }
    void Example(const std::string& commandline, const std::string& comment, const std::string& command = "") {
        m_Examples.push_back({commandline, comment, command});
    }
    void Epilog(const std::string& text) { m_Epilog = text; }

    /*! parse arguments (without the program name); throws OptionError */
    Status Parse(const std::vector<std::string>& args);
    Status Parse(int argc, char** argv);

    /*! name of the selected command (empty if none) */
    const std::string& SelectedCommand() const { return m_SelectedCommand; }
    /*! true if the option (any of its names) was given */
    bool Given(const std::string& name) const;
    /*! the option with this name, e.g., to restrict a shared option to some commands (UsedBy);
     *  throws std::logic_error if there is none */
    Option& Find(const std::string& name);
    /*! current value of the option, as written by PrintSettings (empty if none) */
    std::string Current(const std::string& name) const;
    /*! old names and forms that were used, in the order used (each name once) */
    const std::vector<OldName>& DeprecatedUsed() const { return m_DeprecatedUsed; }
    /*! options that were given but are not used by the selected command (see UsedBy) */
    std::vector<std::string> Unused() const;

    /*! help text; all = false shows only options marked Common(); if a command was selected,
     *  only the options it uses (and with all = false also those that only some commands use,
     *  see UsedBy); lines are wrapped at width; color: headings and option names
     *  in bold (ANSI escape codes) */
    void PrintHelp(std::ostream& os, const std::string& program, bool all, size_t width = 80,
                   bool color = false) const;
    /*! width for the help: that of the terminal (if stdout is one), else $COLUMNS, else 80;
     *  at least 60 and at most 100 */
    static size_t HelpWidth();

    /*! the command and the options that were given or have a value, as --name value lines
     *  (config file format) */
    void PrintSettings(std::ostream& os) const;

    /*! helpers, also used by custom options */
    static long ParseLong(const std::string& option, const std::string& value);
    static double ParseDouble(const std::string& option, const std::string& value);
    static std::vector<long> ParseGrid(const std::string& option, const std::string& value);
    /*! real numbers separated by 'x' (e.g., 1.5x2x1) */
    static std::vector<double> ParseRealGrid(const std::string& option, const std::string& value);
    static std::string FormatReal(double v, int digits);

 private:
    enum class NameKind { Long, Short, Deprecated, Negation };
    Option& Add(const std::string& name, const std::string& arg, const std::string& help);
    void AddName(Option& o, const std::string& name, NameKind kind);
    void CheckFree(const std::string& name) const;
    void ParseList(const std::vector<std::string>& args, int depth, Status& status);
    void Positional(const std::string& token, int depth);
    void NoteDeprecated(const OldName& used);
    void ParseConfigFile(const std::string& file, int depth, Status& status);
    std::string Suggest(const std::string& name) const;
    std::string CommandNoun() const;

    std::vector<std::unique_ptr<Option>> m_Options;
    std::map<std::string, Option*> m_Names;          // all names of all options
    std::vector<std::string> m_Sections;
    std::vector<CommandInfo> m_Commands;
    std::string m_CommandMetavar = "<command>";
    std::string m_CommandTitle = "commands";
    bool m_CommandRequired = false;
    struct ExampleInfo { std::string commandline, comment, command; };
    std::string m_About;
    std::vector<std::string> m_UsageLines;
    std::vector<ExampleInfo> m_Examples;
    std::string m_Epilog;
    std::string m_SelectedCommand;
    std::vector<OldName> m_DeprecatedUsed;
    std::map<std::string, std::function<LegacyForm(const LegacyReader&)>> m_Legacy;
    std::vector<std::string> m_DeferredConfigs;      // old -config files, read after the command line
    bool m_PrintConfig = false;
};

}  // namespace reg

#endif  // _OPTIONTABLE_HPP_
