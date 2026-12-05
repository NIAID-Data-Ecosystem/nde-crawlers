COMPUTATIONAL_TOOL_REQUIRED = [
    "date",
    "includedInDataCatalog",
    "funding",
    "author",
    "description",
    "name"
]
COMPUTATIONAL_TOOL_RECOMMENDED = [
    "citedBy",
    "doi",
    "topicCategory",
    "codeRepository",
    "programmingLanguage",
    "applicationCategory",
    "applicationSubCategory",
    "input",
    "output",
    "featureList",
    "operatingSystem",
    "softwareRequirements",
    "softwareVersion",
    "citation",
    "conditionsOfAccess",
    "dateModified",
    "interactionStatistic",
    "license",
    "identifier",
    "url",
    "creditText",
    "infectiousAgent",
    "healthCondition",
    "species"
]
COMPUTATIONAL_TOOL_REQUIRED_AUGMENTED = ['funding']
COMPUTATIONAL_TOOL_RECOMMENDED_AUGMENTED = [
    "species",
    "infectiousAgent",
    "healthCondition",
    "citation",
    "topicCategory"
]
RESOURCE_CATALOG_REQUIRED = [
    "date",
    "funding",
    "includedInDataCatalog",
    "measurementTechnique",
    "description",
    "name",
    "url",
    "about",
    "genre"
]
RESOURCE_CATALOG_RECOMMENDED = [
    "author",
    "citedBy",
    "doi",
    "infectiousAgent",
    "healthCondition",
    "species",
    "variableMeasured",
    "citation",
    "conditionsOfAccess",
    "dateCreated",
    "dateModified",
    "datePublished",
    "interactionStatistic",
    "isBasedOn",
    "keywords",
    "license",
    "sdPublisher",
    "spatialCoverage",
    "temporalCoverage",
    "usageInfo",
    "identifier",
    "topicCategory",
    "collectionSize",
    "hasAPI",
    "hasDownload",
    "collectionType",
    "creditText",
    "creativeWorkStatus",
    "publishingPrinciples"
]
RESOURCE_CATALOG_REQUIRED_AUGMENTED = ["funding", "measurementTechnique"]
RESOURCE_CATALOG_RECOMMENDED_AUGMENTED = [
    "species",
    "infectiousAgent",
    "healthCondition",
    "citation",
    "topicCategory"
]
DATASET_REQUIRED_FIELDS = [
    "name",
    "description",
    "author",
    "url",
    "measurementTechnique",
    "includedInDataCatalog",
    "distribution",
    "funding",
    "date",
]
DATASET_RECOMMENDED_FIELDS = [
    "dateCreated",
    "dateModified",
    "datePublished",
    "citedBy",
    "doi",
    "infectiousAgent",
    "healthCondition",
    "species",
    "variableMeasured",
    "citation",
    "conditionsOfAccess",
    "isBasedOn",
    "keywords",
    "license",
    "sdPublisher",
    "spatialCoverage",
    "temporalCoverage",
    "topicCategory",
    "identifier",
    "usageInfo",
    "interactionStatistic",
    "sample",
    "creditText",
]
DATASET_REQUIRED_AUGMENTED_FIELDS = ["funding", "measurementTechnique"]
DATASET_RECOMMENDED_AUGMENTED_FIELDS = [
    "species", "infectiousAgent", "healthCondition", "citation", "topicCategory", "citedBy", "interactionStatistic"]
DATA_COLLECTION_REQUIRED = [
    "about",
    "collectionSize",
    "date",
    "dateModified",
    "description",
    "includedInDataCatalog",
    "name",
    "url",
]

DATA_COLLECTION_RECOMMENDED = [
    "author",
    "citation",
    "conditionsOfAccess",
    "creator",
    "creditText",
    "dateCreated",
    "datePublished",
    "exampleOfWork",
    "funding",
    "healthCondition",
    "infectiousAgent",
    "interactionStatistic",
    "isBasedOn",
    "license",
    "measurementTechnique",
    "sameAs",
    "sample",
    "spatialCoverage",
    "species",
    "temporalCoverage",
    "topicCategory",
    "usageInfo",
    "variableMeasured",
]

DATA_COLLECTION_REQUIRED_AUGMENTED = ["funding", "measurementTechnique"]
DATA_COLLECTION_RECOMMENDED_AUGMENTED = [
    "species",
    "infectiousAgent",
    "healthCondition",
    "citation",
    "topicCategory"
]

SAMPLE_REQUIRED_FIELDS = [
    "name",
    "url",
    "identifier",
    "includedInDataCatalog",
    "author",
    "date",
]

SAMPLE_RECOMMENDED_FIELDS = [
    "description",
    "sameAs",
    "conditionsOfAccess",
    "usageInfo",
    "license",
    "cellType",
    "infectiousAgent",
    "species",
    "healthCondition",
    "funding",
    "creditText",
    "anatomicalStructure",
    "sex",
    "developmentalStage",
    "sampleAvailability",
    "sampleProcess",
    "sampleType",
    "collectionMethod",
    "instrument",
    "collector",
    "contributor",
    "citation",
    "dateModified",
    "dateCollected",
    "dateProcessed",
    "interactionStatistic",
    "keywords",
    "sdPublisher",
    "sourceOrganization",
    "spatialCoverage",
    "topicCategory",
    "creativeWorkStatus",
]

SAMPLE_REQUIRED_AUGMENTED_FIELDS = []
SAMPLE_RECOMMENDED_AUGMENTED_FIELDS = [
    "species",
    "infectiousAgent",
    "healthCondition",
    "citation",
    "topicCategory"
]

INFERENCE_REQUIRED_FIELDS = [
    "observationType",
    "includedInDataCatalog",
    "measurementQualifier",
    "measuredProperty",
    "observationAbout",
    "value",
    "url",
    "date",
]

INFERENCE_RECOMMENDED_FIELDS = [
    "semanticMapping",
    "analyticalMethod",
    "infectiousAgent",
    "species",
    "healthCondition",
    "measurementTechnique",
    "measurementDenominator",
    "observationDate",
    "variableMeasured",
    "unitCode",
    "unitText",
    "identifier",
    "name",
    "subjectOf",
]

INFERENCE_REQUIRED_AUGMENTED_FIELDS = []
INFERENCE_RECOMMENDED_AUGMENTED_FIELDS = [
    "species",
    "infectiousAgent",
    "healthCondition",
    "measurementTechnique"
]
