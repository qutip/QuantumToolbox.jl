# Generate the release notes from the pull requests (PRs)
#
# - `.github/workflows/ReleaseNotesCheck.yml` checks that each PR has a label and a "Release notes" section
# - `.github/workflows/bump-version.yml` collects these sections into a draft of the release notes
#
# The draft for the next release can also be printed locally (it requires the GitHub CLI `gh` and `JSON.jl`):
#   julia -e 'include(".github/scripts/release_notes.jl"); print(draft_release_notes())'

using JSON

const REPO = get(ENV, "GITHUB_REPOSITORY", "qutip/QuantumToolbox.jl")
const SKIP_LABEL = "Skip ChangeLog"

# PR label => title in the release notes. If a PR has more than one of these labels, the first one is used.
const CATEGORIES = [
    "breaking" => "🔨 Breaking changes",
    "enhancement" => "🚀 Features",
    "bug" => "🐛 Bug fixes",
]

label_names(pr) = String[label["name"] for label in pr["labels"]]

# the content of the "Release notes" section in the description of a PR
function release_notes_section(body)
    body = replace(something(body, ""), "\r\n" => "\n")
    body = replace(body, r"<!--.*?-->"s => "")
    m = match(r"^## Release notes[ \t]*\n(.*?)(?=^## |\z)"ims, body)
    return m === nothing ? "" : String(strip(m[1]))
end

# format the text as a list, where each item refers to the PR
function format_entry(text, number)
    items = occursin(r"^[-*] ", text) ? split(text, r"\n(?=[-*] )") : ["- " * replace(text, "\n" => "\n  ")]
    return join((add_reference(rstrip(item), number) for item in items), "\n")
end

# add the PR number before any nested list, code block, or additional paragraph
function add_reference(item, number)
    idx = findfirst(r"\n\s*(?:[-*] |```|\n)", item)
    head, tail = idx === nothing ? (item, "") : (item[1:prevind(item, first(idx))], item[first(idx):end])
    occursin(Regex("#$number\\b"), head) && return item
    return replace(head, r"[.:]?$" => punctuation -> " (#$number)" * punctuation; count = 1) * tail
end

last_release_tag() = readchomp(`git describe --tags --abbrev=0 --match "v[0-9]*"`)

function merged_pull_requests(since)
    pulls = Dict{Int, Any}()
    for commit in eachline(`git rev-list $since..HEAD`)
        for pr in JSON.parse(read(`gh api repos/$REPO/commits/$commit/pulls`, String))
            pr["merged_at"] === nothing || (pulls[pr["number"]] = pr)
        end
    end
    return sort!(collect(values(pulls)); by = pr -> pr["number"])
end

function draft_release_notes(pulls = merged_pull_requests(last_release_tag()))
    entries = Dict{String, Vector{String}}()
    for pr in pulls
        labels = label_names(pr)
        SKIP_LABEL in labels && continue
        idx = findfirst(category -> first(category) in labels, CATEGORIES)
        title = idx === nothing ? "Other changes" : last(CATEGORIES[idx])
        text = release_notes_section(pr["body"])
        isempty(text) && (text = pr["title"])
        push!(get!(entries, title, String[]), format_entry(text, pr["number"]))
    end

    # The General registry requires the release notes of a breaking release to mention "breaking"
    get!(entries, last(CATEGORIES[1]), ["None."])

    titles = [last.(CATEGORIES); "Other changes"]
    sections = ["### $title\n\n" * join(entries[title], "\n") for title in titles if haskey(entries, title)]
    return join(["<!-- Write a short introduction here -->"; sections], "\n\n") * "\n"
end

function check_release_notes(pr = JSON.parsefile(ENV["GITHUB_EVENT_PATH"])["pull_request"])
    labels = label_names(pr)
    SKIP_LABEL in labels && return true

    categories = first.(CATEGORIES)
    has_label = any(in(labels), categories)
    has_notes = !isempty(release_notes_section(pr["body"]))
    has_label || println("::error::A maintainer should add one of these labels: $(join(categories, ", ")) (or `$SKIP_LABEL`).")
    has_notes || println("::error::Describe the change for the users in the \"Release notes\" section of the PR description.")
    return has_label && has_notes
end
