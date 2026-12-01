# Public Batch Gene Conservation Visualizer web service — architecture proposal

Status: planning proposal, 2026-12-01. The user explicitly chose a service open
to any user, rather than an invitation-only laboratory pilot. No public service,
cloud account, domain or deployment has been created by this document.

## Product boundary

Build a browser-accessible scientific workspace around the existing Python
engine. Users create a project, supply a query, select assemblies, launch a
stage, review the result, and explicitly continue. They can close the browser
and return from a different computer without losing decisions or stopping a job.
Revisions to models, alignment or outgroup preserve the earlier results and
invalidate affected downstream decisions through the same engine contracts.

Proposed public access policy: anyone can register and run analyses within
published resource limits. Published examples and owner-published result links
can be viewed without an account. New projects are private until their owner
shares them; a public service does not imply publication of uploaded sequences.
Viewing, reviewing and launching computations are separate permissions. This
policy is a proposal; only the public audience is already confirmed by the user.

The first public version should execute a real workflow for a new query, not
only browse the pluripotency results. Provide FASTA input, a supported assembly
catalogue, persistent projects, all review steps, automatic S, structural import,
and downloadable reproducibility packages. Initially define and display supported
predictor models and input limits. Add assembly-accession resolution against an
official source; the current downloader consumes manifests, so accession-to-input
resolution is implementation work, not an existing capability. Large custom
assembly uploads need resumable ingestion and validation before they are offered.

Existing structures and imported AlphaFold results can supply structural evidence.
Running public GPU folding, shared AlphaFold Server submission, unrestricted job
sizes and anonymous compute are separate product/resource decisions. Missing
structures must keep their recorded missing status and budget.

## What the inspected code already supplies

| Existing component | Reuse | Gap for a public service |
| --- | --- | --- |
| `genecontext/project.py`, `project_run.py` | Projects, explicit stage transitions, checksummed inputs, decisions and historical runs | Web identities, ACLs and durable request/job coordination |
| `genecontext/project_review.py`, `stage4_handoff.py` | Validate the exact models, alignment, tree and final handoff | Multi-user review revisions and conflict handling |
| Browser review assets and `stage4_report.txt` | Model/alignment/tree/synteny views and dossiers | Project-scoped URLs and a remote API transport |
| `portable-review/main.go`, `state.go` | Local UI, native tools, saved session file | It is a loopback single-session application, not public authentication |
| `portable-review/stage4.go` | Native Stage4 generation and verified snapshots | It waits synchronously for Python inside the request; public jobs must be detached |
| `docs/STAGE2_QUEUE.md`, `project_run.queue_spec` | Existing persistent prediction queue, resource limits and input deduplication | Adapter from web jobs; retain this dispatcher rather than bypassing it |
| `synteny_auto.py`, frame and score modules | Automatic versioned S preparation and calculation | Execute in a worker; expose status, bounded results and provenance |

The local viewer binds to `127.0.0.1` and authorizes a local session token tied
to its origin. Simply exposing its listening socket or proxying the token does
not provide public user/project isolation. Browser session JSON/IndexedDB is
also insufficient as the authoritative multi-user scientific record.

## Proposed architecture

```mermaid
flowchart LR
    B["Browser: projects and review"] --> W["Web API and access control"]
    W --> D["Accounts, jobs and review revisions"]
    W --> Q["Durable job coordination"]
    Q --> E["Scientific workers: the same Python engine"]
    E --> F["Versioned files, checkpoints and caches"]
    F --> W
    E --> Q
```

Proposed implementation: a thin Python API, with FastAPI as a suitable starting
option; PostgreSQL for web identities, job records and review revisions; shared
scientific files on managed storage. Keep the existing scientific project ledger
and immutable checkpoint files, linked by identifiers and checksums. The database
must not introduce an independent competing interpretation of scientific results.
Reuse the current browser views through a transport/routing layer. A complete
frontend rewrite is not a prerequisite.

An API request validates an action, creates or returns a deduplicated job, and
returns its identifier promptly. A worker performs the CLI/library action outside
the HTTP process. Status, logs and artifacts are subsequently retrieved by job
ID. Page closure or an API restart must not terminate a calculation. Do not use
in-process `BackgroundTasks` for BLAST, prediction, IQ-TREE or S optimization;
the [FastAPI guidance](https://fastapi.tiangolo.com/tutorial/background-tasks/)
also distinguishes heavy computation from small background response tasks.
Celery/Redis is an option to evaluate, not a necessary new dependency: this
project already has durable prediction scheduling.

For the existing research deployment, stage2 jobs must enter its existing shared
queue with pinned sources and verified specifications. Web coordination tracks
the request and ticket; it must not start a second prediction dispatcher. A
standalone installation may have its own configured executor on separate
resources. Resource admission for other stages must account for the same shared
host capacity. A user cannot submit an arbitrary shell command or server path.

Start with a conventional Linux deployment: web/API, database and worker services
separated, even if initially on one physical server. If using existing compute,
place the public endpoint separately and connect a bounded worker to the approved
queue/storage. Do not expose the research host's filesystem or management ports.
Containers and Compose are a reasonable packaging option; the
[Docker deployment documentation](https://docs.docker.com/compose/how-tos/production/)
describes a single-server production arrangement and separate production settings.
The actual host, network access, storage and capacity are not yet verified.

## Scientific state, data and public operation

- Pin each run to a wheel/container digest, model weights, source assembly and
  annotation versions, reference/frame, parameters and exact decision revision.
  Ongoing method changes create new run versions; a web update does not mutate
  old scientific results.
- Share verified public genome/proteome/database caches across jobs. Keep uploaded
  private inputs and project access checks scoped to their owners. Raw inputs
  remain read-only; generated outputs are separate artifacts.
- Save review revisions on the server with author, revision number and exact
  upstream bindings. Concurrent edits to an outdated revision must return a
  conflict, not overwrite another review. Computation completion is not approval.
- Address files by authorized project/artifact IDs. Do not return arbitrary host
  paths or serve an entire scientific working directory. Publish active HTML
  reports through an isolated viewer origin or a reviewed sandboxing arrangement.
- Bound CPU, RAM, disk, simultaneous jobs and retention per user/project. Measure
  representative cold/warm jobs before choosing numerical limits or promising
  queue times. Cancellation and retries must follow tracked jobs and preserve
  completed scientific checkpoints.
- Exports must allow a collaborator to resume the required stage with the same
  tool and dependencies. Large public inputs may use verified source locators;
  private/custom inputs needed for replay must be included or explicitly supplied.
- Monitor job failures, queue depth and storage; test backup restoration and
  cleanup policies. Cleanup must distinguish disposable caches from retained
  decisions and scientific results.

## Implementation tasks and acceptance criteria

These are proposed work items, not a statement that they have been implemented.

| Order | Work item | Done when |
| --- | --- | --- |
| W1 | Specify public workflow, supported inputs and benchmark resource needs | A new-user flow and representative CPU/RAM/disk/cold/warm measurements define explicit service limits |
| W2 | Define a versioned engine service interface and release artifact | The same inputs/decisions produce equivalent CLI and service outputs with a pinned engine version |
| W3 | Add accounts, project permissions and file namespaces | Two users have separate projects; registration is open; sharing distinguishes viewer/editor/runner |
| W4 | Build durable job coordination and the existing-queue adapter | Duplicate clicks return one job; browser/API restart preserves it; stage2 uses the current dispatcher |
| W5 | Add assembly catalogue, accession resolution and verified ingestion | Official inputs are resolved/downloaded once, checked and reusable; invalid/mismatched sources are explained |
| W6 | Connect existing browser review views to the remote API | Model, alignment, outgroup and synteny review work under project-scoped URLs without a local launcher |
| W7 | Persist scientific review revisions and collaboration | Another computer restores choices; simultaneous reviewers get conflict detection; changed evidence invalidates the right approvals |
| W8 | Deliver final reports, structural import, sharing and resumable exports | A user obtains exact/bounded scores and artifacts, publishes a view-only link, and a collaborator resumes from the export |
| W9 | Package public deployment and operations | Reproducible services, HTTPS, isolated workers, resource limits, monitoring, retention and tested backups are configured |
| W10 | Run public-release acceptance checks | New-gene end-to-end workflow, two-user isolation, disconnect/restart, cancellation, malformed inputs, load, CLI equivalence and export/import checks pass |

A practical first vertical slice is: publicly registered user creates a private
project, imports a prepared checkpoint, performs the existing reviews, requests
Stage4, closes the browser, returns to its result and exports it. This is an
engineering milestone while the full input-to-result workflow is connected;
it is not the completion criterion for the public release. The public release
must also accept a new query and run discovery/preparation with the review stops.

The hosting decision needs an identified compute/storage owner, permission for
a public endpoint/domain, expected usage and an operating budget. Deployment and
resource purchases remain outside this planning step.
