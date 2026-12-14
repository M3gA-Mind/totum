# Security Policy

## Supported Versions

This project is pre-1.0. Security fixes target the `main` branch until the
project starts maintaining release branches.

## Reporting A Vulnerability

Please do not open a public issue for a suspected vulnerability.

Use GitHub's [private vulnerability reporting][gh-pvr] for this repository, or
email `security@tinyhumans.ai`. Include:

- a description of the issue;
- affected versions or commits;
- reproduction steps or a proof of concept;
- an impact assessment;
- any suggested fix or mitigation.

We will acknowledge reports as quickly as practical and coordinate disclosure
before publishing details.

[gh-pvr]: https://docs.github.com/en/code-security/security-advisories/guidance-on-reporting-and-writing-information-about-vulnerabilities/privately-reporting-a-security-vulnerability

## Scope

Checking a `*.totum.py` program runs it as Python with your privileges. That is by
design, so a malicious program doing harm is not a vulnerability. Only check programs
you trust.

In scope: flaws that affect people checking programs they trust, and vulnerable
development or CI dependencies with a practical exploit path.
