/*
 * explain.h - the --explain mode.
 *
 * Without it the demonstrations print what happened; with it they print what it
 * means, at the length a room full of people who are not cryptographers needs.
 * The audience these paragraphs are written for is the one that has to decide
 * something about it afterwards - a lawyer, a regulator, a board - so they
 * avoid mathematics entirely and spend their words on what is being claimed,
 * what stops being true, and when.
 *
 * Text is wrapped here rather than in the caller so that the paragraphs can be
 * written as prose in the source, where they can be read and argued with,
 * instead of as a column of printf calls with the line breaks baked in.
 */

#ifndef QSIM_DEMO_EXPLAIN_H
#define QSIM_DEMO_EXPLAIN_H

void explain_enable(void);
int explaining(void);

/* A paragraph, wrapped and indented. A blank line in the text starts a new
 * one; a line beginning with two spaces is passed through as written, which is
 * what tables and file contents need. Does nothing unless --explain was given. */
void say(const char *text);

/* The same, under a heading, for the asides worth setting apart. */
void note(const char *heading, const char *text);

#endif /* QSIM_DEMO_EXPLAIN_H */
