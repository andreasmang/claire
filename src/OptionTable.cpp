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

#include "OptionTable.hpp"

#include <algorithm>
#include <cctype>
#include <cerrno>
#include <cstdlib>
#include <fstream>
#if defined(__unix__) || defined(__APPLE__)
#include <sys/ioctl.h>   // defines NCC (termio), so not included where CLAIRE's NCC is used
#include <unistd.h>
#endif

namespace reg {

namespace {

const size_t kOptionColumn = 32;   // help text of options and commands starts in this column
const size_t kChoiceColumn = 10;   // values of a choice start in this column (their help at kOptionColumn)
const char kNoBreak = '\x01';      // a space at which the help is not wrapped

// bold, and bold underlined (headings), with ANSI escape codes if color is on
struct Style {
    bool color;
    std::string Bold(const std::string& s) const { return color ? "\x1b[1m" + s + "\x1b[0m" : s; }
    std::string Heading(const std::string& s) const { return color ? "\x1b[1;4m" + s + "\x1b[0m" : s; }
};

// "input" -> "Input:"
std::string Title(std::string s) {
    if (!s.empty()) s[0] = static_cast<char>(toupper(static_cast<unsigned char>(s[0])));
    return s + ":";
}

// head (printed as styled, which may contain escape codes) padded to col, followed by text; a head
// that does not leave two spaces before the text goes on its own line (GNU style), with the text
// below it at the same column
std::string Column(const std::string& head, const std::string& styled, size_t col, const std::string& text) {
    if (text.empty()) return styled;
    if (head.size() + 2 > col) return styled + "\n" + std::string(col, ' ') + text;
    return styled + std::string(col - head.size(), ' ') + text;
}

// splits text into lines of at most width characters (at spaces; longer words get a line of their own)
std::vector<std::string> Wrap(const std::string& text, size_t width) {
    std::vector<std::string> lines;
    std::istringstream words(text);
    std::string word, line;
    while (words >> word) {
        if (!line.empty() && line.size() + 1 + word.size() > width) {
            lines.push_back(line);
            line.clear();
        }
        line += (line.empty() ? "" : " ") + word;
    }
    if (!line.empty() || lines.empty()) lines.push_back(line);
    return lines;
}

// head at the left, text from column col on, wrapped to the width (the lines of text, e.g.
// split at '\n' in the help, form one paragraph)
void Emit(std::ostream& os, const std::string& head, const std::string& styled, size_t col,
          const std::vector<std::string>& text, size_t width) {
    const size_t avail = width > col + 20 ? width - col : 20;
    std::string paragraph;
    for (const std::string& t : text) paragraph += (paragraph.empty() ? "" : " ") + t;
    bool first = true;
    for (std::string line : Wrap(paragraph, avail)) {
        std::replace(line.begin(), line.end(), kNoBreak, ' ');
        os << (first ? Column(head, styled, col, line) : std::string(col, ' ') + line) << "\n";
        first = false;
    }
}

// a command line split into lines of at most width characters (with " \" at the end of all but
// the last line; the caller indents the following lines by 4); lines break only before an option,
// which stays with its values
std::vector<std::string> WrapCommand(const std::string& commandline, size_t width) {
    std::vector<std::string> groups;
    std::istringstream words(commandline);
    std::string word;
    while (words >> word) {
        if (groups.empty() || (word.size() > 1 && word[0] == '-')) groups.push_back(word);
        else groups.back() += " " + word;
    }
    std::vector<std::string> lines;
    std::string line;
    for (const std::string& g : groups) {
        const size_t indent = lines.empty() ? 0 : 4;
        if (!line.empty() && indent + line.size() + 1 + g.size() + 2 > width) {
            lines.push_back(line);
            line.clear();
        }
        line += (line.empty() ? "" : " ") + g;
    }
    if (!line.empty()) lines.push_back(line);
    return lines;
}

std::vector<std::string> SplitLines(const std::string& text) {
    std::vector<std::string> lines;
    std::istringstream ss(text);
    std::string line;
    while (std::getline(ss, line)) lines.push_back(line);
    if (lines.empty()) lines.push_back("");
    return lines;
}

std::string Join(const std::vector<std::string>& v, const std::string& sep) {
    std::string s;
    for (size_t i = 0; i < v.size(); ++i) s += (i ? sep : "") + v[i];
    return s;
}

// tokens of a config file: white space separated; '#' starts a comment; "..." for values with spaces
std::vector<std::string> ConfigTokens(std::istream& in, const std::string& file) {
    std::vector<std::string> tokens;
    std::string line;
    while (std::getline(in, line)) {
        size_t i = 0;
        while (i < line.size()) {
            if (isspace(static_cast<unsigned char>(line[i]))) { ++i; continue; }
            if (line[i] == '#') break;
            std::string tok;
            if (line[i] == '"') {
                size_t j = line.find('"', i + 1);
                if (j == std::string::npos) throw OptionError("unmatched '\"' in config file '" + file + "'");
                tok = line.substr(i + 1, j - i - 1);
                i = j + 1;
            } else {
                while (i < line.size() && !isspace(static_cast<unsigned char>(line[i])) && line[i] != '#') tok += line[i++];
            }
            tokens.push_back(tok);
        }
    }
    return tokens;
}

size_t EditDistance(const std::string& a, const std::string& b) {
    std::vector<size_t> prev(b.size() + 1), cur(b.size() + 1);
    for (size_t j = 0; j <= b.size(); ++j) prev[j] = j;
    for (size_t i = 1; i <= a.size(); ++i) {
        cur[0] = i;
        for (size_t j = 1; j <= b.size(); ++j) {
            cur[j] = std::min({prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + (a[i - 1] == b[j - 1] ? 0 : 1)});
        }
        std::swap(prev, cur);
    }
    return prev[b.size()];
}

// built-in options and their old (single-dash) spellings
const char* const kHelp[] = {"-h", "--help", "-help", "-HELP"};
const char* const kHelpAll[] = {"--help-all", "-advanced"};
const char* const kConfig[] = {"--config"};
const char* const kOldConfig[] = {"-config"};   // old rule: the file is read after the command line
const char* const kPrintConfig[] = {"--print-config", "-printconfig"};
const char* const kVersion[] = {"--version"};

template <size_t N> bool In(const std::string& s, const char* const (&names)[N]) {
    for (const char* n : names) if (s == n) return true;
    return false;
}

bool IsBuiltin(const std::string& s) {
    return In(s, kHelp) || In(s, kHelpAll) || In(s, kConfig) || In(s, kOldConfig) || In(s, kPrintConfig)
           || In(s, kVersion);
}

// --no-name for --name, --name for --no-name
std::string NegationOf(const std::string& name) {
    return name.compare(0, 5, "--no-") == 0 ? "--" + name.substr(5) : "--no-" + name.substr(2);
}

bool IsLongName(const std::string& name) {
    return name.size() > 3 && name[0] == '-' && name[1] == '-' && name[2] != '-'
           && std::all_of(name.begin() + 2, name.end(), [](char c) {
                  return islower(static_cast<unsigned char>(c)) || isdigit(static_cast<unsigned char>(c)) || c == '-';
              });
}

}  // namespace

/********************************************************************
 * Option
 *******************************************************************/
OptionTable::Option& OptionTable::Option::Short(const std::string& name) {
    this->m_Table->AddName(*this, name, NameKind::Short);
    return *this;
}

OptionTable::Option& OptionTable::Option::Alias(const std::string& name) {
    this->m_Table->AddName(*this, name, NameKind::Long);
    return *this;
}

OptionTable::Option& OptionTable::Option::Deprecated(const std::string& name) {
    this->m_Table->AddName(*this, name, NameKind::Deprecated);
    return *this;
}

OptionTable::Option& OptionTable::Option::Negatable(std::function<void()> off) {
    if (!this->m_Arg.empty()) throw std::logic_error("only flags can be negated: " + this->m_Name);
    if (!this->m_NegName.empty()) throw std::logic_error("negation registered twice: " + this->m_Name);
    this->m_Table->AddName(*this, NegationOf(this->m_Name), NameKind::Negation);
    this->m_Off = off;
    return *this;
}

void OptionTable::Option::CheckNumber(double v, const std::string& name, const std::string& raw) const {
    if (this->m_HasLo && v < this->m_Lo) {
        throw OptionError(name + " must be at least " + FormatReal(this->m_Lo, 6) + ", got " + raw);
    }
    if (this->m_HasHi && v > this->m_Hi) {
        throw OptionError(name + " must be at most " + FormatReal(this->m_Hi, 6) + ", got " + raw);
    }
    if (!this->m_Allowed.empty()
        && std::find(this->m_Allowed.begin(), this->m_Allowed.end(), v) == this->m_Allowed.end()) {
        std::vector<std::string> valid;
        for (double a : this->m_Allowed) valid.push_back(FormatReal(a, 6));
        throw OptionError("value of " + name + " not supported: " + raw, Join(valid, ", "));
    }
}

/********************************************************************
 * registration
 *******************************************************************/
OptionTable::OptionTable() {
    this->m_Sections.push_back("");
}

void OptionTable::Section(const std::string& title) {
    this->m_Sections.push_back(title);
}

void OptionTable::CheckFree(const std::string& name) const {
    if (IsBuiltin(name)) throw std::logic_error("option name is reserved: " + name);
    if (this->m_Names.count(name) || this->m_Legacy.count(name)) throw std::logic_error("option registered twice: " + name);
    for (const CommandInfo& c : this->m_Commands) {
        if (std::find(c.legacy.begin(), c.legacy.end(), name) != c.legacy.end()) {
            throw std::logic_error("option name used by a command: " + name);
        }
    }
}

void OptionTable::AddName(Option& o, const std::string& name, NameKind kind) {
    bool ok = false;
    switch (kind) {
        case NameKind::Long:
        case NameKind::Negation:
            ok = IsLongName(name);
            break;
        case NameKind::Short:
            ok = name.size() == 2 && name[0] == '-' && isalpha(static_cast<unsigned char>(name[1]));
            break;
        case NameKind::Deprecated:
            ok = name.size() >= 2 && name[0] == '-' && name[1] != '-';
            break;
    }
    if (!ok) throw std::logic_error("malformed option name: " + name);
    this->CheckFree(name);
    this->m_Names[name] = &o;
    switch (kind) {
        case NameKind::Long:
            if (o.m_Name.empty()) o.m_Name = name; else o.m_Aliases.push_back(name);
            break;
        case NameKind::Short:
            if (!o.m_Short.empty()) throw std::logic_error("two short names for " + o.m_Name);
            o.m_Short = name;
            break;
        case NameKind::Deprecated:
            o.m_Deprecated.push_back(name);
            break;
        case NameKind::Negation:
            o.m_NegName = name;
            break;
    }
}

OptionTable::Option& OptionTable::Add(const std::string& name, const std::string& arg, const std::string& help) {
    this->m_Options.emplace_back(new Option());
    Option& o = *this->m_Options.back();
    o.m_Table = this;
    o.m_Arg = arg;
    o.m_Help = help;
    o.m_Section = this->m_Sections.size() - 1;
    this->AddName(o, name, NameKind::Long);
    return o;
}

OptionTable::Option& OptionTable::Flag(const std::string& name, bool* target, const std::string& help) {
    Option& o = this->Add(name, "", help);
    o.m_Set = [target](const std::string&) { *target = true; };
    o.m_Get = [target]() { return *target ? std::string("1") : std::string(); };
    o.m_DefaultOn = *target;
    o.Negatable([target]() { *target = false; });
    return o;
}

OptionTable::Option& OptionTable::Flag(const std::string& name, std::function<void()> action, const std::string& help) {
    Option& o = this->Add(name, "", help);
    o.m_Set = [action](const std::string&) { action(); };
    return o;
}

OptionTable::Option& OptionTable::Counter(const std::string& name, int* target, int max, const std::string& help) {
    Option& o = this->Add(name, "", help);
    o.m_Set = [target, max](const std::string&) { if (*target < max) ++(*target); };
    o.m_InSettings = false;
    return o;
}

OptionTable::Option& OptionTable::String(const std::string& name, std::string* target,
                                         const std::string& help, const std::string& arg) {
    Option& o = this->Add(name, arg, help);
    o.m_Set = [target](const std::string& v) { *target = v; };
    o.m_Get = [target]() { return *target; };
    o.m_Default = *target;
    return o;
}

OptionTable::Option& OptionTable::Value(const std::string& name, const std::string& arg, const std::string& help,
                                        std::function<void(const std::string&)> set,
                                        std::function<std::string()> get) {
    Option& o = this->Add(name, arg, help);
    o.m_Set = set;
    o.m_Get = get;
    if (get) o.m_Default = get();
    return o;
}

namespace {
const OptionTable::ChoiceValue* FindChoice(const std::vector<OptionTable::ChoiceValue>& choices, const std::string& v) {
    for (const auto& c : choices) {
        if (v == c.value || std::find(c.aliases.begin(), c.aliases.end(), v) != c.aliases.end()) return &c;
    }
    return nullptr;
}
std::string ValidChoices(const std::vector<OptionTable::ChoiceValue>& choices) {
    std::vector<std::string> valid;
    for (const auto& c : choices) {
        valid.push_back(c.aliases.empty() ? c.value : c.value + " (or " + Join(c.aliases, ", ") + ")");
    }
    return Join(valid, ", ");
}
}  // namespace

OptionTable::Option& OptionTable::Choice(const std::string& name, const std::string& help,
                                         std::vector<ChoiceValue> values) {
    Option& o = this->Add(name, "<type>", help);
    o.m_IsChoice = true;
    o.m_Choices = values;
    auto selected = std::make_shared<std::string>();
    o.m_Set = [&o, selected](const std::string& v) {
        const ChoiceValue* c = FindChoice(o.m_Choices, v);
        if (c == nullptr) throw OptionError("invalid value for " + o.m_Name + ": " + v, ValidChoices(o.m_Choices));
        c->set();
        *selected = c->value;
    };
    o.m_Get = [&o, selected]() { return selected->empty() ? o.m_Default : *selected; };
    return o;
}

OptionTable::Option& OptionTable::ChoiceList(const std::string& name, const std::string& help,
                                             std::vector<ChoiceValue> values, std::function<void()> clear) {
    Option& o = this->Add(name, "<a,b,...>", help);
    o.m_IsChoice = true;
    o.m_Choices = values;
    if (clear) o.m_Choices.push_back({"none", "nothing (clears the list, e.g., one set in a config file)", nullptr, {}});
    auto selected = std::make_shared<std::vector<std::string>>();
    o.m_Set = [&o, selected, clear](const std::string& v) {
        size_t start = 0;
        while (true) {
            size_t pos = v.find(',', start);
            std::string item = v.substr(start, pos == std::string::npos ? std::string::npos : pos - start);
            if (clear && item == "none") {
                clear();
                selected->clear();
                if (pos == std::string::npos) break;
                start = pos + 1;
                continue;
            }
            const ChoiceValue* c = FindChoice(o.m_Choices, item);
            if (c == nullptr) {
                throw OptionError("invalid value for " + o.m_Name + ": " + (item.empty() ? "(empty)" : item),
                                  ValidChoices(o.m_Choices));
            }
            c->set();
            if (std::find(selected->begin(), selected->end(), c->value) == selected->end()) selected->push_back(c->value);
            if (pos == std::string::npos) break;
            start = pos + 1;
        }
    };
    o.m_Get = [selected]() { return Join(*selected, ","); };
    return o;
}

OptionTable::Option& OptionTable::Grid(const std::string& name, const std::string& arg, const std::string& help,
                                       const std::vector<size_t>& counts,
                                       std::function<void(const std::vector<long>&)> set,
                                       std::function<std::string()> get) {
    Option& o = this->Add(name, arg, help);
    o.m_Set = [&o, arg, counts, set](const std::string& v) {
        std::vector<long> values = ParseGrid(o.m_Name, v);
        if (std::find(counts.begin(), counts.end(), values.size()) == counts.end()) {
            throw OptionError(o.m_Name + " expects " + arg + ", got " + v);
        }
        set(values);
    };
    o.m_Get = get;
    if (get) o.m_Default = get();
    return o;
}

void OptionTable::Legacy(const std::string& oldname, std::function<LegacyForm(const LegacyReader&)> translate) {
    if (oldname.size() < 2 || oldname[0] != '-' || oldname[1] == '-') {
        throw std::logic_error("old option names start with one dash: " + oldname);
    }
    this->CheckFree(oldname);
    this->m_Legacy[oldname] = translate;
}

void OptionTable::NoEffect(const std::string& oldname, int nvalues, const std::string& note) {
    this->Legacy(oldname, [nvalues, note](const LegacyReader& next) {
        for (int i = 0; i < nvalues; ++i) next();
        LegacyForm f;
        f.note = note;
        return f;
    });
}

void OptionTable::Removed(const std::string& name, int nvalues, const std::string& note) {
    if (name.size() < 3 || name.compare(0, 2, "--") != 0) {
        throw std::logic_error("removed options start with two dashes: " + name);
    }
    this->CheckFree(name);
    this->m_Legacy[name] = [nvalues, note](const LegacyReader& next) {
        for (int i = 0; i < nvalues; ++i) next();
        LegacyForm f;
        f.note = note;
        return f;
    };
}

void OptionTable::Command(const CommandInfo& command) {
    for (const std::string& l : command.legacy) this->CheckFree(l);
    this->m_Commands.push_back(command);
}

void OptionTable::CommandTitle(const std::string& metavar, const std::string& title, bool required) {
    this->m_CommandMetavar = metavar;
    this->m_CommandTitle = title;
    this->m_CommandRequired = required;
}

/********************************************************************
 * values
 *******************************************************************/
long OptionTable::ParseLong(const std::string& option, const std::string& value) {
    char* end = nullptr;
    errno = 0;
    long v = std::strtol(value.c_str(), &end, 10);
    if (value.empty() || *end != '\0' || errno == ERANGE) {
        throw OptionError("option " + option + " expects an integer, got '" + value + "'");
    }
    return v;
}

double OptionTable::ParseDouble(const std::string& option, const std::string& value) {
    char* end = nullptr;
    errno = 0;
    double v = std::strtod(value.c_str(), &end);
    if (value.empty() || *end != '\0' || errno == ERANGE) {
        throw OptionError("option " + option + " expects a number, got '" + value + "'");
    }
    return v;
}

std::vector<long> OptionTable::ParseGrid(const std::string& option, const std::string& value) {
    std::vector<long> values;
    size_t start = 0;
    while (true) {
        size_t pos = value.find('x', start);
        std::string part = value.substr(start, pos == std::string::npos ? std::string::npos : pos - start);
        char* end = nullptr;
        errno = 0;
        long v = std::strtol(part.c_str(), &end, 10);
        if (part.empty() || *end != '\0' || errno == ERANGE || v < 1) {
            throw OptionError(option + " expects positive integers separated by 'x' (e.g., 64 or 64x64x32), got "
                              + value);
        }
        values.push_back(v);
        if (pos == std::string::npos) break;
        start = pos + 1;
    }
    return values;
}

std::vector<double> OptionTable::ParseRealGrid(const std::string& option, const std::string& value) {
    std::vector<double> values;
    size_t start = 0;
    while (true) {
        size_t pos = value.find('x', start);
        std::string part = value.substr(start, pos == std::string::npos ? std::string::npos : pos - start);
        char* end = nullptr;
        errno = 0;
        double v = std::strtod(part.c_str(), &end);
        if (part.empty() || *end != '\0' || errno == ERANGE) {
            throw OptionError(option + " expects numbers separated by 'x' (e.g., 2 or 1.5x2x1), got " + value);
        }
        values.push_back(v);
        if (pos == std::string::npos) break;
        start = pos + 1;
    }
    return values;
}

std::string OptionTable::FormatReal(double v, int digits) {
    std::ostringstream ss;
    ss << std::setprecision(digits) << v;
    return ss.str();
}

/********************************************************************
 * parsing
 *******************************************************************/
OptionTable::Status OptionTable::Parse(int argc, char** argv) {
    std::vector<std::string> args;
    for (int i = 1; i < argc; ++i) args.push_back(argv[i]);
    return this->Parse(args);
}

OptionTable::Status OptionTable::Parse(const std::vector<std::string>& args) {
    Status status = Status::Run;
    this->m_PrintConfig = false;
    this->m_DeferredConfigs.clear();
    this->ParseList(args, 0, status);
    // old -config files: read after the command line (old rule: the file overrides it)
    for (size_t n = 0; status == Status::Run && !this->m_DeferredConfigs.empty(); ++n) {
        if (n > 64) throw OptionError("too many config files (-config)");
        const std::string file = this->m_DeferredConfigs.front();
        this->m_DeferredConfigs.erase(this->m_DeferredConfigs.begin());
        this->ParseConfigFile(file, 1, status);
    }
    if (status != Status::Run) return status;
    if (this->m_CommandRequired && this->m_SelectedCommand.empty()) {
        std::vector<std::string> names;
        for (const CommandInfo& c : this->m_Commands) names.push_back(c.name);
        throw OptionError("no " + this->CommandNoun() + " given", Join(names, ", "));
    }
    return this->m_PrintConfig ? Status::PrintConfig : Status::Run;
}

void OptionTable::NoteDeprecated(const OldName& used) {
    for (const auto& d : this->m_DeprecatedUsed) if (d.name == used.name) return;
    this->m_DeprecatedUsed.push_back(used);
}

void OptionTable::ParseConfigFile(const std::string& file, int depth, Status& status) {
    if (depth > 8) throw OptionError("config files nested too deeply: " + file);
    std::ifstream in(file);
    if (!in) throw OptionError("cannot read config file '" + file + "'");
    const std::vector<std::string> tokens = ConfigTokens(in, file);  // names the file itself
    try {
        this->ParseList(tokens, depth, status);
    } catch (const OptionError& e) {
        // name the file (once, for the innermost one)
        const std::string msg = e.what();
        if (msg.find(" (in config file '") != std::string::npos) throw;
        throw OptionError(msg + " (in config file '" + file + "')", e.Valid());
    }
}

// the command metavar without the angle brackets, for messages ("<test>" -> "test")
std::string OptionTable::CommandNoun() const {
    std::string noun = this->m_CommandMetavar;
    if (noun.size() > 2 && noun.front() == '<' && noun.back() == '>') noun = noun.substr(1, noun.size() - 2);
    return noun;
}

void OptionTable::Positional(const std::string& token, int) {
    if (!this->m_Commands.empty()) {
        if (!this->m_SelectedCommand.empty()) {
            // the same command again is fine (e.g., old flags that select it)
            for (const CommandInfo& c : this->m_Commands) {
                if (c.name == this->m_SelectedCommand
                    && (token == c.name || std::find(c.aliases.begin(), c.aliases.end(), token) != c.aliases.end())) {
                    return;
                }
            }
            throw OptionError("unexpected argument: " + token + " (" + this->CommandNoun() + " "
                              + this->m_SelectedCommand + " already given)");
        }
        std::vector<std::string> names;
        std::string suggestion;
        size_t bestdist = 3;  // suggest only close matches
        for (const CommandInfo& c : this->m_Commands) {
            names.push_back(c.name);
            if (token == c.name || std::find(c.aliases.begin(), c.aliases.end(), token) != c.aliases.end()) {
                c.select();
                this->m_SelectedCommand = c.name;
                return;
            }
            std::vector<std::string> all = c.aliases;
            all.push_back(c.name);
            for (const std::string& n : all) {
                size_t d = EditDistance(token, n);
                if (d < bestdist) { bestdist = d; suggestion = c.name; }
            }
        }
        throw OptionError("unknown " + this->CommandNoun() + ": " + token
                          + (suggestion.empty() ? "" : " (did you mean " + suggestion + "?)"), Join(names, ", "));
    }
    throw OptionError("unexpected argument: " + token);
}

void OptionTable::ParseList(const std::vector<std::string>& args, int depth, Status& status) {
    bool endofoptions = false;
    for (size_t i = 0; i < args.size(); ++i) {
        const std::string& token = args[i];
        if (endofoptions || token.size() < 2 || token[0] != '-') {
            this->Positional(token, depth);
            continue;
        }
        if (token == "--") { endofoptions = true; continue; }

        // --name=value
        std::string name = token, value;
        bool hasvalue = false;
        size_t eq = token.find('=');
        if (token.compare(0, 2, "--") == 0 && eq != std::string::npos) {
            name = token.substr(0, eq);
            value = token.substr(eq + 1);
            hasvalue = true;
        }
        auto nextvalue = [&](const std::string& arg) {
            if (hasvalue) return;
            if (i + 1 >= args.size()) throw OptionError("option " + name + " needs a value " + arg);
            value = args[++i];
        };

        if (In(name, kHelp))    { status = Status::Help; return; }
        if (In(name, kHelpAll)) { status = Status::HelpAll; return; }
        if (In(name, kVersion)) { status = Status::Version; return; }
        if (In(name, kPrintConfig)) { this->m_PrintConfig = true; continue; }
        if (In(name, kConfig)) {
            nextvalue("<file>");
            this->ParseConfigFile(value, depth + 1, status);
            if (status != Status::Run) return;
            continue;
        }
        if (In(name, kOldConfig)) {
            nextvalue("<file>");
            std::ifstream in(value);
            if (!in) throw OptionError("cannot read config file '" + value + "'");
            this->NoteDeprecated({name, "--config", "-config still reads the file after the command line, "
                                  "so the file wins; with --config, options given after it win"});
            this->m_DeferredConfigs.push_back(value);
            continue;
        }

        // old forms that are not a simple rename
        auto legacy = this->m_Legacy.find(name);
        if (legacy != this->m_Legacy.end()) {
            const std::string oldname = name;
            bool pending = hasvalue;   // --name=value of a removed option: its first value
            LegacyReader next = [&args, &i, &pending, &value, oldname]() -> std::string {
                if (pending) { pending = false; return value; }
                if (i + 1 >= args.size()) throw OptionError("option " + oldname + " needs a value");
                return args[++i];
            };
            LegacyForm form = legacy->second(next);
            if (pending) throw OptionError("option " + oldname + " does not take a value");
            this->NoteDeprecated({oldname, form.use.empty() ? Join(form.tokens, " ") : form.use, form.note});
            if (!form.tokens.empty()) {
                this->ParseList(form.tokens, depth, status);
                if (status != Status::Run) return;
            }
            continue;
        }

        // old flags that select a command, e.g. -reg
        bool iscommand = false;
        for (const CommandInfo& c : this->m_Commands) {
            if (std::find(c.legacy.begin(), c.legacy.end(), name) != c.legacy.end()) {
                if (!this->m_SelectedCommand.empty() && this->m_SelectedCommand != c.name) {
                    throw OptionError("only one " + this->CommandNoun() + " can be given: "
                                      + this->m_SelectedCommand + ", " + c.name);
                }
                c.select();
                this->m_SelectedCommand = c.name;
                this->NoteDeprecated({name, c.name, ""});
                iscommand = true;
            }
        }
        if (iscommand) continue;

        auto it = this->m_Names.find(name);
        if (it == this->m_Names.end()) {
            std::string suggestion = this->Suggest(name);
            throw OptionError("unknown option: " + name + (suggestion.empty() ? "" : " (did you mean " + suggestion + "?)"));
        }
        Option& o = *it->second;
        if (std::find(o.m_Deprecated.begin(), o.m_Deprecated.end(), name) != o.m_Deprecated.end()) {
            this->NoteDeprecated({name, o.m_Name, ""});
        }
        if (o.m_Arg.empty()) {
            if (hasvalue) throw OptionError("option " + name + " does not take a value");
            if (name == o.m_NegName) {
                o.m_Off();
                o.m_State = -1;
            } else {
                o.m_Set(value);
                o.m_State = 1;
            }
        } else {
            nextvalue(o.m_Arg);
            o.m_GivenValues.push_back(value);
            o.m_Set(value);
        }
        o.m_Given = true;
    }
}

std::string OptionTable::Suggest(const std::string& name) const {
    std::string best;
    size_t bestdist = 3;  // suggest only close matches
    for (const auto& n : this->m_Names) {
        size_t d = EditDistance(name, n.first);
        if (d < bestdist) { bestdist = d; best = n.second->m_Name; }
    }
    // also try the name with the other number of dashes (-grid-size vs --grid-size)
    if (best.empty() && name.size() > 2) {
        std::string other = name[1] == '-' ? name.substr(1) : "-" + name;
        auto it = this->m_Names.find(other);
        if (it != this->m_Names.end()) best = it->second->m_Name;
    }
    return best;
}

std::vector<std::string> OptionTable::Unused() const {
    std::vector<std::string> names;
    if (this->m_SelectedCommand.empty()) return names;
    for (const auto& o : this->m_Options) {
        if (o->m_Given && !o->m_UsedBy.empty()
            && std::find(o->m_UsedBy.begin(), o->m_UsedBy.end(), this->m_SelectedCommand) == o->m_UsedBy.end()) {
            names.push_back(o->m_Name);
        }
    }
    return names;
}

OptionTable::Option& OptionTable::Find(const std::string& name) {
    auto it = this->m_Names.find(name);
    if (it == this->m_Names.end()) throw std::logic_error("no option " + name);
    return *it->second;
}

std::string OptionTable::Current(const std::string& name) const {
    auto it = this->m_Names.find(name);
    return it != this->m_Names.end() && it->second->m_Get ? it->second->m_Get() : std::string();
}

bool OptionTable::Given(const std::string& name) const {
    auto it = this->m_Names.find(name);
    return it != this->m_Names.end() && it->second->m_Given;
}

/********************************************************************
 * help and settings
 *******************************************************************/
void OptionTable::PrintHelp(std::ostream& os, const std::string& program, bool all, size_t width, bool color) const {
    const Style style{color};
    const std::string& cmd = this->m_SelectedCommand;
    const CommandInfo* selected = nullptr;
    for (const CommandInfo& c : this->m_Commands) if (c.name == cmd) selected = &c;

    // what the program (or the command) does, and how to call it
    const std::string name = program + (selected ? " " + cmd : "");
    const std::string about = selected ? Join(SplitLines(selected->help), " ") : this->m_About;
    if (!about.empty()) {
        const size_t col = name.size() + 3;
        const std::vector<std::string> lines = Wrap(about, width > col + 20 ? width - col : 20);
        for (size_t i = 0; i < lines.size(); ++i) {
            os << (i ? std::string(col, ' ') : style.Bold(name) + " - ") << lines[i] << "\n";
        }
        os << "\n";
    }
    std::vector<std::string> usage = this->m_UsageLines;
    if (selected || usage.empty()) {
        usage = {(selected ? cmd + " " : this->m_Commands.empty() ? "" : this->m_CommandMetavar + " ") + "[options]"};
    }
    for (size_t i = 0; i < usage.size(); ++i) {
        os << (i ? "       " : style.Heading("Usage:") + " ") << program << " " << usage[i] << "\n";
    }
    if (!selected && !this->m_Commands.empty()) {
        os << "\n" << style.Heading(Title(this->m_CommandTitle)) << "\n";
        for (const CommandInfo& c : this->m_Commands) {
            std::vector<std::string> help = SplitLines(c.help);
            if (!c.aliases.empty()) help.back() += " [also: " + Join(c.aliases, ", ") + "]";
            Emit(os, "  " + c.name, "  " + style.Bold(c.name), kOptionColumn, help, width);
        }
    }

    // the options, by section
    size_t shown = 0, total = 0;
    for (size_t s = 0; s < this->m_Sections.size(); ++s) {
        std::vector<const Option*> options;
        for (const auto& o : this->m_Options) {
            const bool used = cmd.empty() || o->m_UsedBy.empty()
                              || std::find(o->m_UsedBy.begin(), o->m_UsedBy.end(), cmd) != o->m_UsedBy.end();
            if (o->m_Section != s || !used) continue;
            ++total;
            // in the help of a command, also the options only some commands use (e.g., --labels)
            if (all || o->m_Common || (!cmd.empty() && !o->m_UsedBy.empty())) options.push_back(o.get());
        }
        if (options.empty()) continue;
        shown += options.size();
        os << "\n" << style.Heading(Title(this->m_Sections[s].empty() ? "options" : this->m_Sections[s])) << "\n";
        for (const Option* o : options) {
            const std::string arg = o->m_Arg.empty() ? "" : " " + o->m_Arg;
            const std::string head = (o->m_Short.empty() ? "      " : "  " + o->m_Short + ", ") + o->m_Name + arg;
            const std::string styled = (o->m_Short.empty() ? "      " : "  " + style.Bold(o->m_Short) + ", ")
                                       + style.Bold(o->m_Name) + arg;
            std::vector<std::string> help = SplitLines(o->m_Help);
            if (!o->m_IsChoice && !o->m_Default.empty() && !o->m_Arg.empty()) {
                help.back() += std::string(" [default:") + kNoBreak + o->m_Default + "]";
            }
            if (!o->m_Aliases.empty()) help.back() += " [also: " + Join(o->m_Aliases, ", ") + "]";
            if (all && !o->m_Deprecated.empty()) help.back() += " [old name: " + Join(o->m_Deprecated, ", ") + "]";
            Emit(os, head, styled, kOptionColumn, help, width);
            for (const ChoiceValue& c : o->m_Choices) {
                std::vector<std::string> h = SplitLines(c.help);
                if (all && !c.aliases.empty()) h.back() += " [also: " + Join(c.aliases, ", ") + "]";
                if (c.value == o->m_Default) h.back() += " [default]";
                const std::string value = std::string(kChoiceColumn, ' ') + c.value;
                Emit(os, value, value, kOptionColumn, h, width);
            }
        }
    }
    struct Builtin { const char *shortname, *name, *arg, *help; };
    const Builtin builtins[] = {
        {"-h", "--help",         "",        "show the common options"},
        {"",   "--help-all",     "",        "show all options, with their old names"},
        {"",   "--version",      "",        "show the version and the build configuration"},
        {"",   "--config",       " <file>", "read options from a file ('#' starts a comment)"},
        {"",   "--print-config", "",        "print the settings (config file format) and stop"},
        {"",   "--no-<flag>",    "",        "turn a flag off (e.g., one set in a config file)"},
    };
    os << "\n" << style.Heading("Help and config files:") << "\n";
    for (const Builtin& b : builtins) {
        const std::string sn = b.shortname;
        const std::string head = (sn.empty() ? "      " : "  " + sn + ", ") + b.name + b.arg;
        const std::string styled = (sn.empty() ? "      " : "  " + style.Bold(sn) + ", ") + style.Bold(b.name) + b.arg;
        Emit(os, head, styled, kOptionColumn, {b.help}, width);
    }

    // examples (those of the command, if one was selected), and the text at the end
    std::vector<const ExampleInfo*> examples;
    for (const ExampleInfo& e : this->m_Examples) if (e.command == cmd) examples.push_back(&e);
    if (!examples.empty()) os << "\n" << style.Heading(examples.size() == 1 ? "Example:" : "Examples:") << "\n";
    for (size_t i = 0; i < examples.size(); ++i) {
        if (i) os << "\n";
        if (!examples[i]->comment.empty()) {
            for (const std::string& l : Wrap(examples[i]->comment, width > 24 ? width - 4 : 20)) os << "  # " << l << "\n";
        }
        const std::vector<std::string> lines = WrapCommand(examples[i]->commandline, width > 22 ? width - 2 : 20);
        for (size_t k = 0; k < lines.size(); ++k) {
            os << (k ? "      " : "  ") << lines[k] << (k + 1 < lines.size() ? " \\" : "") << "\n";
        }
    }
    if (!all && shown < total) {
        os << "\n";
        for (const std::string& l : Wrap("This list shows the common options (" + std::to_string(shown) + " of "
                                         + std::to_string(total) + "); --help-all shows all of them.", width)) {
            os << l << "\n";
        }
    }
    if (!this->m_Epilog.empty()) {
        os << "\n";
        for (const std::string& l : SplitLines(this->m_Epilog)) os << l << "\n";
    }
}

size_t OptionTable::HelpWidth() {
    long cols = 0;
#if defined(TIOCGWINSZ)
    struct winsize ws;
    if (isatty(STDOUT_FILENO) && ioctl(STDOUT_FILENO, TIOCGWINSZ, &ws) == 0) cols = ws.ws_col;
#endif
    const char* env = std::getenv("COLUMNS");
    if (cols <= 0 && env != nullptr) cols = std::strtol(env, nullptr, 10);
    if (cols <= 0) cols = 80;
    return static_cast<size_t>(std::min(100L, std::max(60L, cols)));
}

void OptionTable::PrintSettings(std::ostream& os) const {
    os << "# settings (config file format; use with --config)\n";
    if (!this->m_SelectedCommand.empty()) os << this->m_SelectedCommand << "\n";
    for (const auto& o : this->m_Options) {
        if (!o->m_InSettings || (o->m_SettingIfGiven && !o->m_Given)) continue;
        const std::string& name = o->m_Name;
        if (o->m_Arg.empty()) {
            if (o->m_Get) {
                // flags with a bool target: written if they differ from the default
                const bool on = !o->m_Get().empty();
                if (on != o->m_DefaultOn) os << (on ? name : o->m_NegName) << "\n";
            } else if (o->m_State != 0) {
                os << (o->m_State > 0 ? name : o->m_NegName) << "\n";
            }
            continue;
        }
        std::vector<std::string> values;
        if (o->m_Get) {
            std::string v = o->m_Get();
            if (!v.empty()) values.push_back(v);
        } else {
            values = o->m_GivenValues;
        }
        for (const std::string& v : values) {
            bool quote = v.find_first_of(" \t#") != std::string::npos;
            os << name << " " << (quote ? "\"" + v + "\"" : v) << "\n";
        }
    }
}

}  // namespace reg
