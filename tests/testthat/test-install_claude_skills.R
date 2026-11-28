skill_src <- function() system.file("skills", package = "Qploidy2")

test_that("install_claude_skills() copies every skill file, references included", {
  dest <- tempfile("skills")
  on.exit(unlink(dest, recursive = TRUE), add = TRUE)

  installed <- suppressMessages(install_claude_skills(dest_dir = dest))

  src_files <- list.files(skill_src(), recursive = TRUE)
  expect_true(all(c("qploidy2-analysis/SKILL.md", "qploidy2-input-prep/SKILL.md")
                  %in% src_files))
  expect_true(any(startsWith(src_files, "qploidy2-analysis/references/")))
  expect_setequal(installed, file.path(dest, src_files))
  expect_identical(
    unname(tools::md5sum(file.path(dest, src_files))),
    unname(tools::md5sum(file.path(skill_src(), src_files)))
  )
})

test_that("install_claude_skills() skips existing files unless overwrite = TRUE", {
  dest <- tempfile("skills")
  on.exit(unlink(dest, recursive = TRUE), add = TRUE)
  existing <- file.path(dest, "qploidy2-analysis", "SKILL.md")
  dir.create(dirname(existing), recursive = TRUE)
  writeLines("old", existing)

  installed <- suppressMessages(install_claude_skills(dest_dir = dest))
  expect_false(existing %in% installed)
  expect_identical(readLines(existing), "old")

  installed <- suppressMessages(install_claude_skills(dest_dir = dest,
                                                      overwrite = TRUE))
  expect_true(existing %in% installed)
  expect_identical(
    readLines(existing),
    readLines(file.path(skill_src(), "qploidy2-analysis", "SKILL.md"))
  )
})

test_that("install_claude_skills() validates its arguments", {
  expect_error(install_claude_skills(dest_dir = c("a", "b")), "single path")
  expect_error(install_claude_skills(dest_dir = tempdir(), overwrite = NA),
               "TRUE or FALSE")
})
