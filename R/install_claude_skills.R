#' Install Qploidy2 AI Agent Skills
#'
#' Copies the Qploidy2 agent skills shipped with the package
#' (\code{system.file("skills", package = "Qploidy2")}) into a project folder,
#' one folder per skill (\code{<dest_dir>/<skill>/SKILL.md}, plus any
#' \code{references/} files that the skill loads only when needed). The skills
#' match the installed package version and no internet connection is needed.
#'
#' The skills follow the open Agent Skills format
#' (\url{https://agentskills.io/}). With the default \code{dest_dir}, Claude
#' Code loads them when you open the working directory as a project. For other
#' agents, set \code{dest_dir} to the folder your agent reads skills from, e.g.
#' \code{.agents/skills/} (Codex, Cursor, GitHub Copilot, Gemini CLI). Skills
#' can also be installed from GitHub with \code{npx skills add
#' Breeding-Insight/Qploidy2} (see the package README).
#'
#' Two skills are installed: \code{qploidy2-input-prep} (preparing inputs from
#' VCF, Axiom, or Illumina files) and \code{qploidy2-analysis} (standardization,
#' HMM copy number estimation, CN reliability check, diagnostics, filtering, and
#' export). See their \code{SKILL.md} files for the content.
#'
#' @param dest_dir Destination directory for the skills. Defaults to
#'   \code{.claude/skills/} inside the current working directory. Each skill is
#'   written to \code{<dest_dir>/<skill>/}.
#' @param overwrite Logical. If \code{TRUE}, overwrite existing skill files.
#'   Default is \code{FALSE}.
#'
#' @return Invisibly returns the paths of the installed skill files.
#'
#' @examples
#' dest <- file.path(tempdir(), "skills")
#' install_claude_skills(dest_dir = dest)
#' list.files(dest, recursive = TRUE)
#' unlink(dest, recursive = TRUE)
#'
#' \dontrun{
#' # Claude Code, in the current project
#' install_claude_skills()
#'
#' # Agents that read skills from .agents/skills/ (Codex, Cursor, Copilot, ...)
#' install_claude_skills(dest_dir = file.path(getwd(), ".agents", "skills"))
#' }
#'
#' @export
install_claude_skills <- function(dest_dir = file.path(getwd(), ".claude", "skills"),
                                  overwrite = FALSE) {
  if (!is.character(dest_dir) || length(dest_dir) != 1L || is.na(dest_dir)) {
    stop("`dest_dir` must be a single path.")
  }
  if (!is.logical(overwrite) || length(overwrite) != 1L || is.na(overwrite)) {
    stop("`overwrite` must be TRUE or FALSE.")
  }

  src_dir <- system.file("skills", package = "Qploidy2")
  if (!nzchar(src_dir)) {
    stop("Skill files not found in the installed Qploidy2 package.")
  }

  rel_files <- list.files(src_dir, recursive = TRUE)
  installed <- character(0)

  for (rel_path in rel_files) {
    dest_file <- file.path(dest_dir, rel_path)

    if (file.exists(dest_file) && !overwrite) {
      message("Skipping ", rel_path,
              " (already exists). Use overwrite = TRUE to replace.")
      next
    }

    if (!dir.exists(dirname(dest_file))) {
      dir.create(dirname(dest_file), recursive = TRUE)
    }
    if (file.copy(file.path(src_dir, rel_path), dest_file, overwrite = TRUE)) {
      installed <- c(installed, dest_file)
    } else {
      warning("Failed to copy ", rel_path, " to ", dest_file)
    }
  }

  if (length(installed) > 0) {
    message(
      "Installed ", length(installed), " skill file(s) in ", dest_dir, ".\n",
      "Claude Code loads skills from .claude/skills/; other agents often use ",
      ".agents/skills/ (set dest_dir)."
    )
  }

  invisible(installed)
}
