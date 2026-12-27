# immune-cell-rnaseq-analysis: engineering guide

## Business requirements

Readers need to distinguish public source material from authored visualizations and published analysis summaries.

**Required outcome**: Keep figure attribution and dataset ownership visible to readers.

**Acceptance scenario**: Follow one figure link from the README and check that it resolves and that the accompanying caption identifies the corresponding source.

## Architecture

```mermaid
flowchart LR
    A["Public references"] ==> B["Analysis records"] ==> C["Result files"] ==> D["Reader-facing figures"]
```

**Implementation and design references**: [README.md](README.md) · [results](results) · [assets](assets)

**Design tradeoff**: External references can move. Record stable identifiers and keep attribution alongside exported figures.

## Software development lifecycle

This is a proposed change and release process. The checks below are acceptance criteria, not a historical test report.

1. **Plan**: Record the affected user journey and a reproducible example of the current behavior. Use the acceptance scenario above as the starting point.
2. **Design**: Identify the boundary that changes in the diagram. Describe the input, expected result and failure behavior before changing the implementation.
3. **Build**: Keep the change and its fixture together. Update the linked reference if the observable behavior changes.
4. **Verify**: Review the rendered document and link inventory. Preserve existing dataset terms and keep identifiable records out of examples.
5. **Release and maintain**: Record the revision, environment and observed results. Recheck the acceptance scenario after publication. If it regresses, restore the last verified revision and attach the failing example to the follow-up issue.

## Future enhancements

These proposals are outside the current release commitment.

* **Next**: Publish an accessible figure index with descriptive alternate text.
* **Later**: Add a citation file with stable links to the public sources.

## Reuse

The [MIT license](LICENSE) covers original contributions by Rupeshwar Rao. Other contributors retain their rights. Third-party code, course materials, datasets, media and dependencies remain subject to their respective terms.
