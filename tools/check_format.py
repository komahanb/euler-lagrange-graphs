#!/usr/bin/env python3
# The formatting rules of the contract interface, statically enforced.
#
#   usage: check_format.py check <directory>
#          check_format.py align <file>...
#
# check reports every line of every .f90 file under the directory that
# breaks a rule, and fails if there is one; githooks/pre-commit runs it
# on the staged contract/interface. align rewrites the files given with
# their declarations and use statements aligned, by the same rules that
# check reads, so the two never disagree. align fixes what a rule fixes
# mechanically: tabs, trailing spaces, blank lines and alignment.
#
# The rules:
#   1. no tab and no trailing space;
#   2. a comment line, banners aside, ends by column 72;
#   3. no two blank lines in a row;
#   4. a file opens with a banner block that ends with the author line;
#   5. every function and subroutine is led by a banner block and one
#      blank line;
#   6. in an abstract interface, each banner block begins "Interface
#      for", and a blank line follows the function or subroutine line,
#      and the import line, and precedes the end line;
#   7. in every run of declarations, the commas after the type, the ::,
#      the => or =, and the trailing comments stand in one column; in
#      every run of use statements, the commas after the module names;
#      in every run of assignments, the = (or the => of pointers);
#   8. no declared name of one letter, except the symbols of the
#      formulas, each of its own type: z, g, r, u, v and J a field, L a
#      Lagrangian, M a minimizer, P a partitioner, a and b the integer
#      indices of the blocks;
#   9. every named constant and every component of a type says what it
#      is, in a trailing comment or a comment on the line before it;
#  10. in a do loop, an if block or a select, a blank line follows the
#      line that opens a body (the do line, the line ending in then, an
#      else, a class is, a case) and precedes the line that closes it
#      (end do, end if, end select, else, class is, case), so the
#      body stands apart and its assignments form a run of their own
#      under rule 7; only a do loop directly inside another opens and
#      ends without it, and a body of one statement, an error stop
#      aside, has no blank line in it;
#  11. every error stop says why it stops, in a message, and an error
#      stop on a line of its own has a blank line before and after it;
#  12. a blank line comes before every do loop, if block and select
#      and after its end, except where a comment leads the block, or a block opens
#      just before it, or a block ends or continues just after its end;
#  13. every do loop is named, name: do, and its end do repeats the name;
#  14. every function and subroutine says whether it is pure or impure;
#  15. an integer variable named by a plural is a count, and its name
#      begins with num_;
#  16. every paragraph of a banner block is a sentence that ends with a
#      period, or a colon before what it introduces;
#  17. continuous comes before discrete: a type or procedure named
#      continuous_<name> precedes discrete_<name> in its file;
#  18. every if block is named, name: if (...) then, and its end if
#      repeats the name; an if on one line, the short form, takes no
#      name and stays as it is;
#  19. a short if is a condition, apart from the statements around it:
#      a blank line before and after it, unless a comment leads it, a
#      block opens just before it or closes just after it, or another
#      short if is beside it;
#  20. no blank line between a do line and the do line just inside it,
#      nor between an end do and the end do just outside it;
#  21. no blank line between two declarations: the arguments, the
#      result and the locals of a procedure form one run under rule 7;
#  22. no object of a derived type is on both sides of an assignment:
#      h = f + g and call f % add(g), never f = f + g. gfortran releases
#      a polymorphic f before it reads the right side, so the result is
#      wrong. A number is not concerned: count = count + 1.
#
# Author: Komahan Boopathy (komahan@gatech.edu)

import os
import re
import sys

FIELD = r'(type|class)\((field|continuous_field|discrete_field)\)'
SYMBOLS = {
    'z': FIELD, 'g': FIELD, 'u': FIELD, 'v': FIELD, 'J': FIELD,
    'r': r'(type|class)\((residual|continuous_residual|discrete_residual)\)',
    'L': r'(type|class)\((lagrangian|continuous_lagrangian|discrete_lagrangian)\)',
    'M': r'(type|class)\((minimizer|newton)\)',
    'P': r'(type|class)\((partitioner|minimum_cut)\)',
    'a': r'integer\b', 'b': r'integer\b',
}

BANNER = re.compile(r'^\s*!(=+|-+)!\s*$')
PROCEDURE = re.compile(
    r'^\s*((pure|elemental|recursive|impure|module)\s+)*'
    r'((real|integer|logical|type|class|character)(\([^)]*\))?\s+)?'
    r'(function|subroutine)\s+\w+\s*\(')
END_PROCEDURE = re.compile(r'^\s*end\s+(function|subroutine)\b')
DECLARATION = re.compile(
    r'^(\s*)(type\(|class\(|real\b|integer\b|logical\b|character\b|procedure\b)')
TYPE_DEFINITION = re.compile(r'^\s*type\s*(,|::)')
USE = re.compile(r'^(\s*)use\s+(\w+)\s*,\s*only\s*:\s*(.*)$')
KEYWORD = re.compile(
    r'^\s*(if|else|do|call|allocate|deallocate|select|case|class|type|return|exit|cycle|'
    r'error|end|use|import|implicit|private|public|contains|procedure|module|program|'
    r'submodule|function|subroutine|interface|abstract|integer|real|logical|character|'
    r'print|write|read|where|forall|block|associate|stop)\b')


def find_comment(line):
    """The column of the ! that opens a comment, or -1."""
    quote = None
    for i, ch in enumerate(line):
        if quote:
            if ch == quote:
                quote = None
        elif ch in "'\"":
            quote = ch
        elif ch == '!':
            return i
    return -1


def strip_comment(line):
    at = find_comment(line)
    return line if at < 0 else line[:at]


def is_comment(line):
    return line.lstrip().startswith('!')


def split_top(text, separator):
    """text split at the first separator outside parentheses."""
    depth = 0
    for i in range(len(text)):
        ch = text[i]
        if ch == '(':
            depth += 1
        elif ch == ')':
            depth -= 1
        elif depth == 0 and text.startswith(separator, i):
            return text[:i], text[i + len(separator):]
    return text, None


def is_declaration(line):
    code = strip_comment(line)
    return (DECLARATION.match(line) is not None and '::' in code
            and TYPE_DEFINITION.match(line) is None and '&' not in code)


def parse(line):
    at = find_comment(line)
    comment = line[at:].strip() if at >= 0 else ''
    code = line if at < 0 else line[:at]
    left, right = code.split('::', 1)
    kind, attributes = split_top(left.strip(), ',')
    attributes = (attributes or '').strip()
    right = right.strip()
    operator, value = None, ''
    name, rest = split_top(right, '=>')
    if rest is not None:
        operator, value = '=>', rest.strip()
    else:
        name, rest = split_top(right, '=')
        if rest is not None and not rest.startswith('='):
            operator, value = '=', rest.strip()
        else:
            name = right
    return kind.strip(), attributes, name.strip(), operator, value, comment


def align_declarations(lines):
    indent = re.match(r'^\s*', lines[0]).group(0)
    parsed = [parse(line) for line in lines]
    kinds = max(len(p[0]) for p in parsed)
    widest = max(len(p[1]) for p in parsed)
    any_attributes = any(p[1] for p in parsed)
    names = max([len(p[2]) for p in parsed if p[3]] or [0])
    prefixes = []
    for kind, attributes, name, operator, value, comment in parsed:
        left = kind.ljust(kinds)
        if attributes:
            left += ', ' + attributes.ljust(widest)
        elif any_attributes:
            left += ' ' * (2 + widest)
        right = name.ljust(names) + ' ' + operator + ' ' + value if operator else name
        prefixes.append(indent + left + ' :: ' + right)
    column = max([len(prefixes[i]) for i, p in enumerate(parsed) if p[5]] or [0]) + 3
    return [prefix.ljust(column) + p[5] if p[5] else prefix.rstrip()
            for prefix, p in zip(prefixes, parsed)]


def align_uses(lines):
    matches = [USE.match(line) for line in lines]
    width = max(len(m.group(2)) for m in matches)
    return [m.group(1) + 'use ' + m.group(2).ljust(width) + ', only : ' + m.group(3).strip()
            for m in matches]


def find_assignment(line, operator):
    """(target, value) of an assignment by operator, or None."""
    code = strip_comment(line)
    if is_comment(line) or not code.strip() or '&' in code or KEYWORD.match(line):
        return None
    target, value = split_top(code.strip(), '=>' if operator == '=>' else '=')
    if value is None or not target.strip():
        return None
    if operator == '=' and (value.startswith('=') or value.startswith('>')
                            or target.rstrip().endswith(('<', '>', '/', '='))):
        return None
    if not re.match(r'^[A-Za-z_][\w%() ,:]*$', target.strip()):
        return None
    return target.strip(), value.strip()


def align_assignments(lines, operator):
    indent = re.match(r'^\s*', lines[0]).group(0)
    pairs = [find_assignment(line, operator) for line in lines]
    width = max(len(target) for target, _ in pairs)
    out = []
    for line, (target, value) in zip(lines, pairs):
        at = find_comment(line)
        comment = '   ' + line[at:].strip() if at >= 0 else ''
        out.append(indent + target.ljust(width) + ' ' + operator + ' ' + value + comment)
    return out


def find_runs(lines, test):
    """The runs of consecutive lines that pass test, at one indentation."""
    i = 0
    while i < len(lines):
        if not test(lines[i]):
            i += 1
            continue
        indent = re.match(r'^\s*', lines[i]).group(0)
        j = i
        while j + 1 < len(lines) and test(lines[j + 1]) \
                and re.match(r'^\s*', lines[j + 1]).group(0) == indent:
            j += 1
        yield i, j
        i = j + 1


DO = re.compile(r'^\s*(\w+\s*:\s*)?do\b')
NAMED_DO = re.compile(r'^\s*(\w+)\s*:\s*do\b')
END_DO_NAMED = re.compile(r'^\s*end\s*do\s+(\w+)\s*$')


ERROR_STOP = re.compile(r'\berror\s+stop\b')
ALONE = re.compile(r'^\s*error\s+stop\b')


END_BLOCK = re.compile(r'^\s*end\s*(do|if|select)\b')
BRANCH = re.compile(r'^\s*(else\b|case\b|class\s+(is|default)\b|type\s+is\b)')
SELECT = re.compile(r'^\s*(\w+\s*:\s*)?select\s+(type|case)\b')
OPENS = re.compile(r'^\s*(\w+\s*:\s*)?(do\b|select\b|else\b|case\b|class\s+(is|default)\b|type\s+is\b|block\b|.*\bthen\s*$)')
CLOSES = re.compile(r'^\s*(end\b|else\b|case\b|class\s+(is|default)\b|type\s+is\b|contains\b)')


def opens_block(line):
    """True when line opens a do loop, an if block or a select."""
    code = strip_comment(line)
    return (DO.match(code) is not None or SELECT.match(code) is not None
            or (re.search(r'\bthen\s*$', code) is not None and BRANCH.match(code) is None))


def find_bodies(lines):
    """The bodies of the do loops and if blocks, as pairs of the line
    that opens each and the line that closes it; an else line closes
    one body and opens the next."""
    pairs, stack = [], []
    for number, line in enumerate(lines):
        code = strip_comment(line)
        if END_BLOCK.match(code) or BRANCH.match(code):
            if stack:
                opening = stack.pop()
                if any(line.strip() != '' for line in lines[opening + 1:number]):
                    pairs.append((opening, number))
        if opens_block(line) or BRANCH.match(code):
            stack.append(number)
    return pairs


def is_one_statement(lines, opening, closing):
    """True when the body between the two lines is one statement, an
    error stop aside, and has no comment and no block in it."""
    body = [line for line in lines[opening + 1:closing] if line.strip() != '']
    if not body or any(is_comment(line) or opens_block(line) for line in body):
        return False
    codes = [strip_comment(line).rstrip() for line in body]
    return (ALONE.match(codes[0]) is None
            and all(code.endswith('&') for code in codes[:-1])
            and not codes[-1].endswith('&'))


def lacks_opening_blank(lines, opening, closing):
    """True when the body lacks the blank line after its opening line;
    only a do loop opening just inside another goes without it."""
    following = lines[opening + 1]
    nested = DO.match(lines[opening]) is not None and DO.match(following) is not None
    return following.strip() != '' and not nested


def lacks_closing_blank(lines, opening, closing):
    """True when the body lacks the blank line before its closing line;
    only a do loop ending just inside another goes without it."""
    preceding = lines[closing - 1]
    nested = (re.match(r'^\s*end\s*do\b', lines[closing]) is not None
              and re.match(r'^\s*end\s*do\b', preceding) is not None)
    return preceding.strip() != '' and not nested


def lacks_leading_blank(lines, number):
    """True when the do loop or if block opening at line number lacks
    the blank line before it."""
    if not opens_block(lines[number]) or number == 0:
        return False
    preceding = lines[number - 1]
    return (preceding.strip() != '' and not is_comment(preceding)
            and not OPENS.match(strip_comment(preceding)))


def lacks_trailing_blank(lines, number):
    """True when the end do or end if at line number lacks the blank
    line after it."""
    if END_BLOCK.match(lines[number]) is None or number + 1 >= len(lines):
        return False
    following = lines[number + 1]
    return following.strip() != '' and not CLOSES.match(following)


def space_interfaces(lines):
    """Puts the blank lines of rule 6 into every abstract interface."""
    out, abstract, body = [], False, False
    for number, line in enumerate(lines):
        if re.match(r'^\s*abstract interface\b', line):
            abstract = True
        elif re.match(r'^\s*end interface\b', line):
            abstract = False
        if abstract and END_PROCEDURE.match(line) and out and out[-1].strip() != '':
            out.append('')
        if abstract and line.strip().startswith('import ::') and out and out[-1].strip() != '':
            out.append('')
        out.append(line)
        following = lines[number + 1] if number + 1 < len(lines) else ''
        opens = PROCEDURE.match(line) and not END_PROCEDURE.match(line)
        if abstract and (opens or line.strip().startswith('import ::')) and following.strip() != '':
            out.append('')
    return out


def collapse_blanks(lines):
    """Removes the second of two blank lines in a row."""
    out = []
    for line in lines:
        if line.strip() == '' and out and out[-1].strip() == '':
            continue
        out.append(line)
    return out


SHORT_IF = re.compile(r'^\s*if\s*\(')


def is_condition(line):
    """True when line begins an if of one line, the short form."""
    code = strip_comment(line)
    return SHORT_IF.match(code) is not None and re.search(r'\bthen\s*$', code) is None


def find_statement_end(lines, number):
    """The last line of the statement that begins at line number."""
    while number + 1 < len(lines) and strip_comment(lines[number]).rstrip().endswith('&'):
        number += 1
    return number


def lacks_condition_opening_gap(lines, number):
    """True when the short if at line number follows another statement
    with no blank line between; a comment that leads it, a line that
    opens a block, and another short if go without one."""
    if not is_condition(lines[number]) or number == 0:
        return False
    preceding = lines[number - 1]
    if preceding.strip() == '' or is_comment(preceding) or OPENS.match(strip_comment(preceding)):
        return False
    start = number - 1
    while start > 0 and strip_comment(lines[start - 1]).rstrip().endswith('&'):
        start -= 1
    return not is_condition(lines[start])


def lacks_condition_closing_gap(lines, number):
    """True when the statement ending at line number is a short if and
    another statement follows it with no blank line between; a line
    that closes a block, and another short if go without one."""
    start = number
    while start > 0 and strip_comment(lines[start - 1]).rstrip().endswith('&'):
        start -= 1
    if not is_condition(lines[start]) or find_statement_end(lines, start) != number:
        return False
    if number + 1 >= len(lines):
        return False
    following = lines[number + 1]
    return (following.strip() != '' and not CLOSES.match(following)
            and not is_condition(following))


def join_nested_loops(lines):
    """Removes the blank lines between a do line and the do line just
    inside it, and between an end do and the end do just outside it."""
    out = []
    for line in lines:
        if out and line.strip() != '':
            last = len(out) - 1
            while last >= 0 and out[last].strip() == '':
                last -= 1
            both_open = last >= 0 and DO.match(out[last]) and DO.match(line)
            both_close = last >= 0 and END_DO_LINE.match(out[last]) and END_DO_LINE.match(line)
            if both_open or both_close:
                del out[last + 1:]
        out.append(line)
    return out


END_DO_LINE = re.compile(r'^\s*end\s*do\b')


def join_declarations(lines):
    """Removes a blank line between two declarations, so that the
    declarations of a procedure form one run."""
    return [line for number, line in enumerate(lines)
            if not (line.strip() == '' and 0 < number < len(lines) - 1
                    and is_declaration(lines[number - 1]) and is_declaration(lines[number + 1]))]


def space_lines(lines):
    lines = [line.expandtabs(8).rstrip() for line in lines]
    lines = join_nested_loops(lines)
    lines = join_declarations(lines)
    lines = space_interfaces(lines)
    dropped = set()
    for opening, closing in find_bodies(lines):
        if is_one_statement(lines, opening, closing):
            dropped.update(number for number in range(opening + 1, closing)
                           if lines[number].strip() == '')
    lines = [line for number, line in enumerate(lines) if number not in dropped]
    openings, closings = set(), set()
    for opening, closing in find_bodies(lines):
        if is_one_statement(lines, opening, closing):
            continue
        if lacks_opening_blank(lines, opening, closing):
            openings.add(opening)
        if lacks_closing_blank(lines, opening, closing):
            closings.add(closing)
    out = []
    for number, line in enumerate(lines):
        if out and out[-1].strip() != '' and (number in closings or lacks_leading_blank(lines, number)
                                              or ALONE.match(line)
                                              or lacks_condition_opening_gap(lines, number)):
            out.append('')
        out.append(line)
        if number + 1 < len(lines) and lines[number + 1].strip() != '' \
                and (number in openings or lacks_trailing_blank(lines, number) or ALONE.match(line)
                     or lacks_condition_closing_gap(lines, number)):
            out.append('')
    return collapse_blanks(out)


def align_lines(lines):
    lines = list(lines)
    for i, j in list(find_runs(lines, is_declaration)):
        lines[i:j + 1] = align_declarations(lines[i:j + 1])
    for i, j in list(find_runs(lines, lambda line: USE.match(line) is not None)):
        lines[i:j + 1] = align_uses(lines[i:j + 1])
    for operator in ('=', '=>'):
        test = lambda line, operator=operator: find_assignment(line, operator) is not None
        for i, j in list(find_runs(lines, test)):
            lines[i:j + 1] = align_assignments(lines[i:j + 1], operator)
    return lines


def list_entities(line):
    """The names a declaration declares, each with whether it is an
    array."""
    if not is_declaration(line) or line.lstrip().startswith('procedure'):
        return []
    head, names = strip_comment(line).split('::', 1)
    dimensioned = re.search(r'\bdimension\b', head) is not None
    found, depth, current = [], 0, ''
    for ch in names + ',':
        if ch == '(':
            depth += 1
        elif ch == ')':
            depth -= 1
        elif ch == ',' and depth == 0:
            name = re.split(r'\s*=', current.strip())[0].strip()
            if name:
                found.append((re.match(r'\w+', name).group(0), dimensioned or '(' in name))
            current = ''
            continue
        current += ch
    return found


def list_names(line):
    if not is_declaration(line) or line.lstrip().startswith('procedure'):
        return []
    names = strip_comment(line).split('::', 1)[1]
    found, depth, current = [], 0, ''
    for ch in names:
        if ch == '(':
            depth += 1
        elif ch == ')':
            depth -= 1
        elif ch == ',' and depth == 0:
            found.append(current)
            current = ''
            continue
        if depth == 0:
            current += ch
    found.append(current)
    return [re.split(r'\s*=', name.strip())[0].strip() for name in found if name.strip()]


UNIT = re.compile(r'^\s*(program|module|submodule)\b(?!\s+(procedure|subroutine|function|pure|impure))')
END_UNIT = re.compile(r'^\s*end\s+(program|module|submodule|function|subroutine)\b')
DERIVED = re.compile(r'^\s*(type|class)\s*\(')
SELECTED = re.compile(r'\bselect\s+type\s*\(\s*(\w+)\s*=>')


def join_statements(lines):
    """The statements of the lines, as pairs of the first line of each
    and its code, without comments, literals and continuation marks."""
    found, start, code = [], None, ''
    for number, line in enumerate(lines):
        part = re.sub(r"'[^']*'|\"[^\"]*\"", "''", strip_comment(line)).strip()
        if part == '':
            continue
        if start is None:
            start = number
        code += ' ' + part.lstrip('&').rstrip('&').strip()
        if not part.endswith('&'):
            found.append((start, code.strip()))
            start, code = None, ''
    return found


def find_components(paths):
    """The names that are components of a derived type in the files, and
    never components of an intrinsic one."""
    derived, intrinsic = set(), set()
    for path in paths:
        with open(path) as handle:
            lines = handle.read().split('\n')
        definition = False
        for line in lines:
            if TYPE_DEFINITION.match(line):
                definition = True
            elif re.match(r'^\s*(contains|end type)\b', line):
                definition = False
            elif definition and is_declaration(line):
                names = [name.lower() for name in list_names(line)]
                (derived if DERIVED.match(line) else intrinsic).update(names)
    return derived - intrinsic


def find_repeated_objects(lines, components):
    """The assignments that have one object of a derived type on both
    sides, as pairs of the line and the object."""
    found, scopes, definition = [], [{}], False
    for number, code in join_statements(lines):
        if TYPE_DEFINITION.match(code):
            definition = True
        elif re.match(r'^\s*end type\b', code):
            definition = False
        if definition:
            continue
        if END_UNIT.match(code):
            if len(scopes) > 1:
                scopes.pop()
        elif UNIT.match(code) or PROCEDURE.match(code):
            scopes.append({})
        if is_declaration(code):
            for name in list_names(code):
                scopes[-1][name.lower()] = DERIVED.match(code) is not None
            continue
        selected = SELECTED.search(code)
        if selected:
            scopes[-1][selected.group(1).lower()] = True
        assignment = find_assignment(re.sub(r'^\s*if\s*\(', 'if (', code), '=')
        if assignment is None and SHORT_IF.match(code):
            condition, rest = split_condition(code)
            assignment = find_assignment(rest, '=') if rest else None
        if assignment is None:
            continue
        target = re.sub(r'\s+', '', assignment[0]).lower()
        path = re.sub(r'\([^()]*\)', '', target).split('%')
        if len(path) == 1:
            known = next((scope[path[0]] for scope in reversed(scopes) if path[0] in scope), False)
        else:
            known = path[-1] in components
        value = re.sub(r'\s+', '', assignment[1]).lower()
        if known and re.search(r'(?<![\w%])' + re.escape(target) + r'(?!\w)(?!=(?!=))', value):
            found.append((number, assignment[0].strip()))
    return found


def split_condition(code):
    """The condition of a short if, and the statement that follows it."""
    start = code.index('(')
    depth = 0
    for i in range(start, len(code)):
        depth += {'(': 1, ')': -1}.get(code[i], 0)
        if depth == 0:
            return code[start + 1:i], code[i + 1:].strip()
    return code[start + 1:], ''


def check(path, components):
    with open(path) as handle:
        lines = handle.read().split('\n')
    if lines and lines[-1] == '':
        lines.pop()
    failures = []

    def fail(number, rule):
        failures.append('%s:%d: %s' % (path, number + 1, rule))

    # 1, 2, 3
    for number, line in enumerate(lines):
        if '\t' in line:
            fail(number, 'a tab')
        if line != line.rstrip():
            fail(number, 'a trailing space')
        if is_comment(line) and not BANNER.match(line) and len(line) > 72:
            fail(number, 'a comment past column 72')
        if number and line.strip() == '' and lines[number - 1].strip() == '':
            fail(number, 'two blank lines in a row')

    # 4
    if not lines or not BANNER.match(lines[0]):
        fail(0, 'the file does not open with a banner')
    else:
        close = next((k for k in range(1, len(lines)) if BANNER.match(lines[k])), None)
        if close is None or 'Author: Komahan Boopathy' not in lines[close - 1]:
            fail(0, 'the opening banner block does not end with the author line')

    # 5, 6
    abstract = False
    for number, line in enumerate(lines):
        if re.match(r'^\s*abstract interface\b', line):
            abstract = True
        elif re.match(r'^\s*end interface\b', line):
            abstract = False
        if PROCEDURE.match(line) and not END_PROCEDURE.match(line):
            if number < 2 or lines[number - 1].strip() != '' or not BANNER.match(lines[number - 2]):
                fail(number, 'a procedure not led by a banner block and one blank line')
            elif abstract:
                opening = number - 3
                while opening > 0 and not BANNER.match(lines[opening]):
                    opening -= 1
                if not lines[opening + 1].strip().startswith('! Interface for'):
                    fail(number, 'an interface whose banner does not begin "Interface for"')
            if abstract:
                if number + 1 >= len(lines) or lines[number + 1].strip() != '':
                    fail(number, 'no blank line after the interface line')
                end = number
                while end < len(lines) and not END_PROCEDURE.match(lines[end]):
                    end += 1
                for inner in range(number, end):
                    if lines[inner].strip().startswith('import ::'):
                        if lines[inner - 1].strip() != '' or lines[inner + 1].strip() != '':
                            fail(inner, 'no blank line before and after import')
                if end < len(lines) and lines[end - 1].strip() != '':
                    fail(end, 'no blank line before the end of the interface')

    # 7
    for number, (line, want) in enumerate(zip(lines, align_lines(lines))):
        if line != want:
            fail(number, 'not aligned; expected: ' + want.strip())

    # 8
    for number, line in enumerate(lines):
        for name in list_names(line):
            if len(name) != 1:
                continue
            if name not in SYMBOLS:
                fail(number, 'a name of one letter, ' + name + ': name its role')
            elif re.match(r'^\s*' + SYMBOLS[name], strip_comment(line)) is None:
                fail(number, 'the symbol ' + name + ' declared as another type: name its role')

    # 15
    for number, line in enumerate(lines):
        head = strip_comment(line).split('::', 1)[0]
        if not is_declaration(line) or not re.match(r'^\s*integer\b', head) \
                or re.search(r'\bparameter\b', head):
            continue
        for name, array in list_entities(line):
            if not array and name.endswith('s') and not name.startswith(('num_', 'number_of_')):
                fail(number, 'a count named without num_, ' + name)

    # 16
    number = 0
    while number < len(lines):
        if not BANNER.match(lines[number]):
            number += 1
            continue
        close = number + 1
        while close < len(lines) and is_comment(lines[close]) and not BANNER.match(lines[close]):
            close += 1
        if close < len(lines) and BANNER.match(lines[close]):
            paragraph = None
            for row in range(number + 1, close + 1):
                text = lines[row].strip().lstrip('!').strip() if row < close else ''
                if text:
                    paragraph = row
                elif paragraph is not None:
                    last = lines[paragraph].rstrip()
                    if not (last.endswith('.') or last.endswith(':') or 'Author:' in last):
                        fail(paragraph, 'a paragraph of a banner block that does not end its sentence')
                    paragraph = None
            number = close + 1
        else:
            number = close

    # 17
    first = {}
    for number, line in enumerate(lines):
        named = re.match(r'^\s*(type\b[^:!]*::|(\w+\s+)*(function|subroutine)\s+)\s*(continuous|discrete)_(\w+)', line)
        if named and not END_PROCEDURE.match(line) and not is_comment(line):
            first.setdefault((named.group(4), named.group(5)), number)
    for (kind, name), number in first.items():
        if kind == 'discrete' and first.get(('continuous', name), -1) > number:
            fail(number, 'discrete_' + name + ' before continuous_' + name)

    # 12
    for number in range(len(lines)):
        if lacks_leading_blank(lines, number):
            fail(number, 'no blank line before the block')
        if lacks_trailing_blank(lines, number):
            fail(number, 'no blank line after the end of the block')

    # 14
    for number, line in enumerate(lines):
        if PROCEDURE.match(line) and not END_PROCEDURE.match(line) and not is_comment(line) \
                and re.search(r'\b(pure|impure)\b', line.split('(')[0]) is None:
            fail(number, 'a procedure that does not say whether it is pure or impure')

    # 11
    for number, line in enumerate(lines):
        code = strip_comment(line)
        found = ERROR_STOP.search(code)
        if not found:
            continue
        if not re.match(r'^\s*[\'"]', line[found.end():]):
            fail(number, 'an error stop that does not say why it stops')
        if ALONE.match(line) and (lines[number - 1].strip() != ''
                                  or number + 1 >= len(lines) or lines[number + 1].strip() != ''):
            fail(number, 'an error stop without a blank line before and after it')

    # 10
    for opening, closing in find_bodies(lines):
        if is_one_statement(lines, opening, closing):
            if any(line.strip() == '' for line in lines[opening + 1:closing]):
                fail(opening, 'a blank line in a body of one statement')
            continue
        if lacks_opening_blank(lines, opening, closing):
            fail(opening, 'no blank line after the line that opens the body')
        if lacks_closing_blank(lines, opening, closing):
            fail(closing, 'no blank line before the line that closes the body')

    # 19
    for number in range(len(lines)):
        if lacks_condition_opening_gap(lines, number):
            fail(number, 'no blank line before the short if')
        if lacks_condition_closing_gap(lines, number):
            fail(number, 'no blank line after the short if')

    # 22
    for number, name in find_repeated_objects(lines, components):
        fail(number, name + ' on both sides of an assignment: name the result, or call ' + name + ' % add')

    # 21
    for number in range(1, len(lines) - 1):
        if lines[number].strip() == '' and is_declaration(lines[number - 1]) \
                and is_declaration(lines[number + 1]):
            fail(number, 'a blank line between two declarations')

    # 20
    for number, line in enumerate(lines):
        if line.strip() != '' or number == 0:
            continue
        last = number - 1
        following = number + 1
        while following < len(lines) and lines[following].strip() == '':
            following += 1
        if following < len(lines) and lines[last].strip() != '':
            both_open = DO.match(lines[last]) and DO.match(lines[following])
            both_close = END_DO_LINE.match(lines[last]) and END_DO_LINE.match(lines[following])
            if both_open or both_close:
                fail(number, 'a blank line between nested do loops')

    # 18
    labels = []
    for number, line in enumerate(lines):
        code = strip_comment(line)
        if re.match(r'^\s*if\s*\(', code) and re.search(r'\bthen\s*$', code):
            fail(number, 'an if block without a name')
            labels.append(None)
        elif re.match(r'^\s*\w+\s*:\s*if\s*\(', code):
            if re.search(r'\bthen\s*$', code) is None:
                fail(number, 'a named if that is not a block')
            labels.append(re.match(r'^\s*(\w+)', code).group(1))
        elif re.match(r'^\s*end\s*if\b', code):
            label = labels.pop() if labels else None
            closing = re.match(r'^\s*end\s*if\s+(\w+)\s*$', code)
            if label and (closing is None or closing.group(1).lower() != label.lower()):
                fail(number, 'an end if that does not repeat the name of its if, ' + label)

    # 13
    names = []
    for number, line in enumerate(lines):
        if DO.match(line):
            named = NAMED_DO.match(line)
            if named is None:
                fail(number, 'a do loop without a name')
            names.append(named.group(1) if named else None)
        elif re.match(r'^\s*end\s*do\b', line):
            name = names.pop() if names else None
            closing = END_DO_NAMED.match(line)
            if name and (closing is None or closing.group(1).lower() != name.lower()):
                fail(number, 'an end do that does not repeat the name of its loop, ' + name)

    # 9
    definition = False
    for number, line in enumerate(lines):
        if TYPE_DEFINITION.match(line):
            definition = True
            continue
        if re.match(r'^\s*(contains|end type)\b', line):
            definition = False
        constant = is_declaration(line) and re.search(r'\bparameter\b', strip_comment(line))
        component = definition and is_declaration(line)
        if (constant or component) and find_comment(line) < 0 \
                and not is_comment(lines[number - 1]):
            fail(number, 'a constant or component that does not say what it is')

    return failures


def main():
    if len(sys.argv) < 3 or sys.argv[1] not in ('check', 'align'):
        print(__doc__ if __doc__ else 'usage: check_format.py check <directory> | align <file>...')
        return 2
    if sys.argv[1] == 'align':
        for path in sys.argv[2:]:
            with open(path) as handle:
                text = handle.read()
            ending = '\n' if text.endswith('\n') else ''
            lines = text[:-1].split('\n') if ending else text.split('\n')
            with open(path, 'w') as handle:
                handle.write('\n'.join(align_lines(space_lines(lines))) + ending)
        return 0
    paths = [os.path.join(folder, name) for folder, _, names in os.walk(sys.argv[2])
             for name in sorted(names) if name.endswith('.f90')]
    components = find_components(paths)
    failures = []
    for path in paths:
        failures += check(path, components)
    for failure in failures:
        print(' ' + failure)
    if failures:
        print(' FAIL : the formatting rules are broken in %d places' % len(failures))
        return 1
    print(' PASS : the formatting rules hold')
    return 0


if __name__ == '__main__':
    sys.exit(main())
