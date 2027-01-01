# Generate the changelog page from
# - the release notes in the GitHub releases, for the versions released after `CHANGELOG.md` was frozen
# - `CHANGELOG.md`, for all the previous versions

using Changelog
using Downloads
using JSON

function fetch_releases(repo)
    headers = ["Accept" => "application/vnd.github+json"]
    token = get(ENV, "GITHUB_TOKEN", "")
    isempty(token) || push!(headers, "Authorization" => "Bearer $token")

    releases = []
    for page in Iterators.countfrom(1)
        url = "https://api.github.com/repos/$repo/releases?per_page=100&page=$page"
        batch = JSON.parse(String(take!(Downloads.download(url, IOBuffer(); headers = headers))))
        append!(releases, batch)
        length(batch) < 100 && return releases
    end
    return
end

function release_to_markdown(release)
    body = replace(something(release["body"], ""), "\r\n" => "\n")

    # remove the title and the lists of PRs and issues added by TagBot
    body = replace(body, r"\A## QuantumToolbox v.*\n" => "")
    body = replace(body, r"^\*\*(Merged pull requests|Closed issues):\*\*.*"ms => "")

    body = replace(body, r"^## "m => "### ") # the second level is used for the versions
    body = replace(body, r"(?<![\w\[/&])#(\d+)\b" => s"[#\1]") # converted to a link by Changelog.jl
    return """
    ## [$(release["tag_name"])]
    Release date: $(first(release["published_at"], 10))

    $(strip(body))

    """
end

function generate_changelog(changelog_file, output_file; repo)
    content = read(changelog_file, String)
    frozen = match(r"^## \[(v[\d.]+)\].*"ms, content) # from the latest version in the file to the end

    releases = try
        fetch_releases(repo)
    catch
        get(ENV, "CI", "false") == "true" && rethrow()
        @warn "Cannot get the release notes from GitHub. The changelog page will only contain `CHANGELOG.md`."
        []
    end
    # the tags of the libraries do not start with `v`
    filter!(r -> !r["draft"] && occursin(r"^v\d+\.\d+\.\d+$", r["tag_name"]), releases)
    filter!(r -> VersionNumber(r["tag_name"]) > VersionNumber(frozen[1]), releases)
    sort!(releases; by = r -> VersionNumber(r["tag_name"]), rev = true)

    header = """
    # ChangeLog

    The release notes of `QuantumToolbox.jl`, which are also available in the [GitHub releases](https://github.com/$repo/releases).

    """
    mktempdir() do dir
        file = joinpath(dir, "CHANGELOG.md")
        write(file, header, release_to_markdown.(releases)..., frozen.match)
        Changelog.generate(Changelog.Documenter(), file, output_file; repo = repo, branch = "main")
    end
    return
end
