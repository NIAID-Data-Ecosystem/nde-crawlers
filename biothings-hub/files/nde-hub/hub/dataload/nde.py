import datetime
import inspect
import os
import shutil
import time

from biothings.hub.dataload.dumper import BaseDumper
from biothings.hub.dataload.storage import IgnoreDuplicatedStorage
from biothings.hub.dataload.uploader import BaseSourceUploader
from biothings.utils.dataload import merge_struct
from config import CRAWLER_OUTPUT_DATA_ROOT, DATA_ARCHIVE_ROOT
from utils import iter_ndjson, nde_upload_wrapper

__all__ = [
    "NDEFileSystemDumper",
    "NDESourceUploader",
    "NDESourceSampleUploader",
    "NDECombinedUploader",
]


class NDEFileSystemDumper(BaseDumper):
    """
    NDE Base Dumper

    This will create hard links for files from a given source
    """

    SCHEDULE = "0 5,17 * * *"  # 5am, 5pm

    @property
    def SRC_ROOT_FOLDER(self):
        if not self.SRC_NAME:
            raise RuntimeError
        return os.path.join(DATA_ARCHIVE_ROOT, self.SRC_NAME)

    def create_todump_list(self, force=False, **kwargs):
        """
        This gets called by method `dump`, to populate self.to_dump
        """
        # source location in same shared volume
        src_name = self.SRC_NAME
        release_filename = os.path.join(CRAWLER_OUTPUT_DATA_ROOT, f"{src_name}_crawled", "release.txt")
        if not os.path.exists(release_filename):
            # probably not crawled yet
            self.to_dump = []
            return
        data_filename = os.path.join(os.path.dirname(release_filename), "data.ndjson")
        # cat file and delay 5 seconds to sync release.txt issue with mnt from su07
        os.system("cat " + release_filename)
        time.sleep(5)

        # read crawled release string
        with open(release_filename, "r") as fh:
            next_release = fh.readline(63)
        # if a current dump exist, check release newer
        if not force and self.current_data_folder:
            existing_release_fn = os.path.join(self.current_data_folder, "release.txt")
            with open(existing_release_fn, "r") as fh:
                existing_release = fh.readline(63)
            ex_rl_dt = datetime.datetime.fromisoformat(existing_release.replace("Z", "+00:00"))
            nxt_rl_dt = datetime.datetime.fromisoformat(next_release.replace("Z", "+00:00"))
            # same release
            if ex_rl_dt == nxt_rl_dt:
                self.to_dump = []
                return
            elif ex_rl_dt > nxt_rl_dt:
                raise RuntimeError("Crawled release is older than dumped release")
            elif ex_rl_dt < nxt_rl_dt:
                pass
            else:
                raise RuntimeError("???")
        # either current dump does not exist or release is older
        self.release = next_release
        local_release_fn = os.path.join(self.new_data_folder, "release.txt")
        local_data_fn = os.path.join(self.new_data_folder, "data.ndjson")
        self.to_dump = [
            {"remote": release_filename, "local": os.path.abspath(local_release_fn)},
            {"remote": data_filename, "local": os.path.abspath(local_data_fn)},
        ]

    def remote_is_better(self, remotefile, localfile):
        """
        If there is a simple method to check whether remote is better
        """
        raise RuntimeError("remote_is_better is not available in NDEFileSystemDumper")

    def download(self, remotefile, localfile):
        """
        Create hard link
        """
        target_dir = os.path.dirname(localfile)
        os.makedirs(target_dir, exist_ok=True)
        try:
            os.link(remotefile, localfile)
        except OSError:
            # if link does not work, let's just download the file, e.g. when source/target is a mounted network folder
            shutil.copy(remotefile, localfile)

    @property
    def client(self):
        # overrides the parent class
        return None

    def prepare_client(self):
        raise RuntimeError("prepare_client method of NDEFileSystemDumper and its " "descendents must not be called")

    def release_client(self):
        # dump will always call this method so we have to allow it
        if inspect.stack()[1].function == "dump":
            return
        raise RuntimeError("release_client method of NDEFileSystemDumper and its " "descendents must not be called")

    def need_prepare(self):
        raise RuntimeError("need_prepare method of NDEFileSystemDumper and its " "descendents must not be called")


class NDESourceUploader(BaseSourceUploader):
    storage_class = IgnoreDuplicatedStorage
    keep_archive = 8

    @nde_upload_wrapper
    def load_data(self, data_folder):
        yield from iter_ndjson(data_folder)

    @classmethod
    def get_mapping(cls):
        defined_term_mapping = {
            "properties": {
                "@id": {"type": "keyword"},
                "@type": {"type": "keyword", "copy_to": ["all"]},
                "additionalType": {"type": "keyword", "copy_to": ["all"]},
                "alternateName": {
                    "type": "keyword",
                    "normalizer": "keyword_lowercase_normalizer",
                    "copy_to": ["all"],
                },
                "description": {"type": "text", "copy_to": ["all"]},
                "identifier": {"type": "text", "copy_to": ["all"]},
                "inDefinedTermSet": {"type": "keyword", "copy_to": ["all"]},
                "name": {
                    "type": "keyword",
                    "normalizer": "keyword_lowercase_normalizer",
                    "copy_to": ["all"],
                    "fields": {"raw": {"type": "keyword"}},
                },
                "propertyID": {"type": "keyword", "copy_to": ["all"]},
                "sameAs": {"type": "keyword", "copy_to": ["all"]},
                "url": {"type": "text", "copy_to": ["all"]},
                "value": {"type": "text", "copy_to": ["all"]},
            }
        }
        statistical_variable_mapping = {
            "properties": {
                **defined_term_mapping["properties"],
                "constraintProperty": {"type": "keyword", "copy_to": ["all"]},
                "populationType": {"type": "keyword", "copy_to": ["all"]},
                "statType": {"type": "keyword", "copy_to": ["all"]},
            }
        }
        creative_work_mapping = {
            "properties": {
                "@id": {"type": "keyword"},
                "@type": {"type": "keyword", "copy_to": ["all"]},
                "description": {"type": "text", "copy_to": ["all"]},
                "identifier": {"type": "text", "copy_to": ["all"]},
                "includedInDataCatalog": {
                    "properties": {
                        "@type": {"type": "text"},
                        "alternateName": {"type": "keyword", "copy_to": ["all"]},
                        "archivedAt": {"type": "text", "copy_to": ["all"]},
                        "identifier": {"type": "keyword", "copy_to": ["all"]},
                        "name": {"type": "keyword", "copy_to": ["all"]},
                        "url": {"type": "text"},
                        "versionDate": {"type": "date"},
                    }
                },
                "name": {"type": "text", "analyzer": "nde_analyzer", "copy_to": ["all"]},
                "relationship": {"type": "text", "copy_to": ["all"]},
                "url": {"type": "text", "copy_to": ["all"]},
            }
        }
        semantic_triple_mapping = {
            "properties": {
                "@type": {"type": "keyword", "copy_to": ["all"]},
                "inversePredicate": defined_term_mapping,
                "isSymmetric": {"type": "boolean"},
                "name": {"type": "text", "analyzer": "nde_analyzer", "copy_to": ["all"]},
                "tripleObject": defined_term_mapping,
                "tripleObjectQualifier": defined_term_mapping,
                "triplePredicate": defined_term_mapping,
                "triplePredicateQualifier": defined_term_mapping,
                "tripleSubject": defined_term_mapping,
                "tripleSubjectQualifier": defined_term_mapping,
            }
        }
        mapping = {
            "_meta": {
                "properties": {
                    "completeness": {
                        "properties": {
                            "augmented_recommended_ratio": {"type": "float"},
                            "augmented_required_ratio": {"type": "float"},
                            "recommended_max_score": {"type": "integer"},
                            "recommended_score": {"type": "integer"},
                            "recommended_score_ratio": {"type": "float"},
                            "required_max_score": {"type": "integer"},
                            "required_ratio": {"type": "float"},
                            "required_score": {"type": "integer"},
                            "total_max_score": {"type": "integer"},
                            "total_recommended_augmented": {"type": "integer"},
                            "total_required_augmented": {"type": "integer"},
                            "total_score": {"type": "integer"},
                            "weighted_score": {"type": "float"},
                        }
                    },
                    "lineage": {
                        "type": "nested",
                        "include_in_root": True,
                        "properties": {"taxon": {"type": "integer"}, "parent_taxon": {"type": "integer"}},
                    },
                    "recommended_augmented_fields": {"type": "keyword"},
                    "required_augmented_fields": {"type": "keyword"},
                    "recommended_fields": {"type": "keyword"},
                    "required_fields": {"type": "keyword"},
                }
            },
            "@context": {
                "type": "text",
                "fields": {"keyword": {"type": "keyword", "ignore_above": 256}},
            },
            "@id": {"type": "keyword", "normalizer": "keyword_lowercase_normalizer"},
            "@type": {"type": "keyword", "copy_to": ["all"]},
            "about": {
                "properties": {
                    "@type": {"type": "text"},
                    "description": {"type": "text"},
                    "displayName": {"type": "text", "analyzer": "nde_analyzer", "copy_to": ["all"]},
                    "name": {"type": "keyword", "copy_to": ["all"]},
                    "url": {"type": "text"},
                }
            },
            "abstract": {"type": "text", "analyzer": "nde_analyzer", "copy_to": ["all"]},
            # acd_niaid records the kind of data a study released here ("Patient-Level
            # Data"), matching the Sample mapping's additionalType.
            "additionalType": {"type": "keyword", "copy_to": ["all"]},
            "all": {
                "type": "text",
                "analyzer": "nde_analyzer",
                "fields": {"keyword": {"type": "keyword", "ignore_above": 256}},
            },
            "aggregateRating": {
                "properties": {
                    "@type": {"type": "text"},
                    "ratingCount": {"type": "unsigned_long"},
                    "ratingValue": {"type": "double"},
                    "reviewAspect": {"type": "text"},
                }
            },
            "analyticalMethod": defined_term_mapping,
            "alternateName": {"type": "text", "copy_to": ["all"]},
            "applicationCategory": {
                "type": "keyword",
                "normalizer": "keyword_lowercase_normalizer",
                "copy_to": ["all"],
                "fields": {"raw": {"type": "keyword"}},
            },
            "applicationSubCategory": {
                "properties": {
                    "@type": {"type": "text"},
                    "identifier": {"type": "text", "copy_to": ["all"]},
                    "name": {"type": "keyword", "copy_to": ["all"]},
                    "url": {"type": "keyword"},
                }
            },
            "applicationSuite": {"type": "text", "analyzer": "nde_analyzer", "copy_to": ["all"]},
            "author": {
                "properties": {
                    "@type": {"type": "text"},
                    "affiliation": {
                        "properties": {
                            "@type": {"type": "keyword", "copy_to": ["all"]},
                            "identifier": {"type": "keyword", "copy_to": ["all"]},
                            "name": {"type": "keyword", "copy_to": ["all"]},
                            "sameAs": {"type": "keyword", "copy_to": ["all"]},
                            "url": {"type": "keyword"},
                        }
                    },
                    "email": {"type": "text", "copy_to": ["all"]},
                    "familyName": {"type": "text", "copy_to": ["all"]},
                    "givenName": {"type": "text", "copy_to": ["all"]},
                    "identifier": {"type": "text", "copy_to": ["all"]},
                    "name": {"type": "text", "copy_to": ["all"]},
                    "role": {"type": "keyword"},
                    "title": {"type": "text"},
                    "url": {"type": "keyword"},
                }
            },
            "availableOnDevice": {"type": "keyword", "normalizer": "keyword_lowercase_normalizer"},
            "citation": {
                "properties": {
                    "@type": {"type": "keyword"},
                    "abstract": {"type": "text"},
                    "author": {
                        "properties": {
                            "@type": {"type": "text"},
                            "familyName": {"type": "text", "copy_to": ["all"]},
                            "givenName": {"type": "text", "copy_to": ["all"]},
                            "name": {"type": "text", "copy_to": ["all"]},
                        }
                    },
                    "citation": {"type": "text"},
                    "datePublished": {"type": "date"},
                    "description": {"type": "text"},
                    "doi": {"type": "keyword", "copy_to": ["all"]},
                    "fromMDC": {"type": "boolean"},
                    "fromPMID": {"type": "boolean"},
                    "identifier": {"type": "keyword", "copy_to": ["all"]},
                    "issueNumber": {"type": "text"},
                    "journalName": {"type": "keyword", "copy_to": ["all"]},
                    "journalNameAbbrev": {"type": "keyword", "copy_to": ["all"]},
                    "name": {"type": "text", "analyzer": "nde_analyzer", "copy_to": ["all"]},
                    "pagination": {"type": "text"},
                    "pmid": {"type": "text", "copy_to": ["all"]},
                    "url": {"type": "keyword"},
                    "volumeNumber": {"type": "text"},
                }
            },
            "citedBy": {
                "properties": {
                    "@type": {"type": "keyword"},
                    "abstract": {"type": "text"},
                    "author": {
                        "properties": {
                            "@type": {"type": "text"},
                            "familyName": {"type": "text", "copy_to": ["all"]},
                            "givenName": {"type": "text", "copy_to": ["all"]},
                            "name": {"type": "text", "copy_to": ["all"]},
                        }
                    },
                    "citation": {"type": "text"},
                    "datePublished": {"type": "date"},
                    "description": {"type": "text"},
                    "doi": {"type": "keyword", "copy_to": ["all"]},
                    "fromMDC": {"type": "boolean"},
                    "fromPMID": {"type": "boolean"},
                    "identifier": {"type": "keyword", "copy_to": ["all"]},
                    "issueNumber": {"type": "text"},
                    "journalName": {"type": "keyword", "copy_to": ["all"]},
                    "journalNameAbbrev": {"type": "keyword", "copy_to": ["all"]},
                    "name": {"type": "text", "analyzer": "nde_analyzer", "copy_to": ["all"]},
                    "pagination": {"type": "text"},
                    "pmid": {"type": "text", "copy_to": ["all"]},
                    "url": {"type": "keyword"},
                    "volumeNumber": {"type": "text"},
                }
            },
            "codeRepository": {
                "type": "text",
                "fields": {"keyword": {"type": "keyword", "ignore_above": 256}},
            },
            "collectionSize": {
                "properties": {
                    "@type": {"type": "keyword"},
                    "maxValue": {"type": "double"},
                    "minValue": {"type": "double"},
                    "unitText": {"type": "keyword"},
                    "value": {"type": "integer"},
                }
            },
            "collectionType": {"type": "keyword"},
            "conditionsOfAccess": {"type": "keyword"},
            "contentSize": {"type": "text"},
            "contentUrl": {
                "type": "text",
                "fields": {"keyword": {"type": "keyword", "ignore_above": 256}},
            },
            "contributor": {
                "properties": {
                    "@id": {
                        "type": "text",
                        "fields": {"keyword": {"type": "keyword", "ignore_above": 256}},
                    },
                    "@type": {
                        "type": "text",
                        "fields": {"keyword": {"type": "keyword", "ignore_above": 256}},
                    },
                    "affiliation": {
                        "type": "text",
                        "fields": {"keyword": {"type": "keyword", "ignore_above": 256}},
                    },
                    "email": {
                        "type": "text",
                        "fields": {"keyword": {"type": "keyword", "ignore_above": 256}},
                    },
                    "name": {
                        "type": "text",
                        "fields": {"keyword": {"type": "keyword", "ignore_above": 256}},
                    },
                }
            },
            "creativeWorkStatus": {"type": "keyword"},
            "creator": {
                "properties": {
                    "@type": {"type": "text"},
                    "affiliation": {
                        "properties": {
                            "@type": {"type": "keyword", "copy_to": ["all"]},
                            "name": {"type": "keyword", "copy_to": ["all"]},
                            "sameAs": {"type": "keyword", "copy_to": ["all"]},
                        }
                    },
                    "email": {"type": "text", "copy_to": ["all"]},
                    "familyName": {"type": "text", "copy_to": ["all"]},
                    "givenName": {"type": "text", "copy_to": ["all"]},
                    "identifier": {"type": "text", "copy_to": ["all"]},
                    "name": {"type": "text", "copy_to": ["all"]},
                    "role": {"type": "keyword"},
                    "title": {"type": "text"},
                    "url": {"type": "keyword"},
                }
            },
            "creditText": {"type": "text"},
            "curatedBy": {
                "properties": {
                    "@type": {"type": "text"},
                    "name": {"type": "keyword", "copy_to": ["all"]},
                    "url": {"type": "text"},
                    "versionDate": {"type": "date"},
                }
            },
            "date": {"type": "date"},
            "dateCreated": {"type": "date"},
            "dateModified": {"type": "date"},
            "datePublished": {"type": "date"},
            "description": {
                "type": "text",
                "analyzer": "nde_analyzer",
                "copy_to": ["all"],
                "fields": {"raw": {"type": "text"}},
            },
            "disambiguatingDescription": {"type": "text", "analyzer": "nde_analyzer", "copy_to": ["all"]},
            "discussionUrl": {"type": "text", "copy_to": ["all"]},
            "distribution": {
                "properties": {
                    "@id": {"type": "keyword"},
                    "@type": {"type": "keyword"},
                    "contentSize": {"type": "text"},
                    "contentUrl": {"type": "text"},
                    "dateCreated": {"type": "date"},
                    "dateModified": {"type": "date"},
                    "datePublished": {"type": "date"},
                    "description": {"type": "text", "analyzer": "nde_analyzer"},
                    "encodingFormat": {
                        "type": "text",
                        "fields": {"keyword": {"type": "keyword", "ignore_above": 256}},
                    },
                    "identifier": {"type": "keyword"},
                    "name": {"type": "keyword"},
                }
            },
            "doi": {"type": "text", "copy_to": ["all"], "fields": {"keyword": {"type": "keyword"}}},
            "downloadUrl": {"type": "text", "copy_to": ["all"]},
            "exampleOfWork": {
                "properties": {
                    "@type": {"type": "keyword"},
                    "about": {
                        "properties": {
                            "@type": {"type": "keyword"},
                            "description": {"type": "text", "copy_to": ["all"]},
                            "displayName": {"type": "text", "copy_to": ["all"]},
                            "identifier": {"type": "text", "copy_to": ["all"]},
                            "inDefinedTermSet": {"type": "text", "copy_to": ["all"]},
                            "name": {
                                "type": "keyword",
                                "normalizer": "keyword_lowercase_normalizer",
                                "copy_to": ["all"],
                                "fields": {"raw": {"type": "keyword"}},
                            },
                            "url": {"type": "text", "copy_to": ["all"]},
                        }
                    },
                    "encodingFormat": {
                        "properties": {
                            "@type": {"type": "keyword"},
                            "identifier": {"type": "text", "copy_to": ["all"]},
                            "inDefinedTermSet": {"type": "text", "copy_to": ["all"]},
                            "name": {
                                "type": "keyword",
                                "normalizer": "keyword_lowercase_normalizer",
                                "copy_to": ["all"],
                                "fields": {"raw": {"type": "keyword"}},
                            },
                            "url": {"type": "text", "copy_to": ["all"]},
                        }
                    },
                    "potentialAction": {
                        "properties": {
                            "@type": {"type": "keyword"},
                            "name": {"type": "text", "copy_to": ["all"]},
                            "description": {"type": "text"},
                            "url": {"type": "text", "copy_to": ["all"]},
                            "actionProcess": {
                                "properties": {
                                    "@type": {"type": "keyword"},
                                    "name": {"type": "text", "copy_to": ["all"]},
                                    "url": {"type": "text", "copy_to": ["all"]},
                                    "description": {"type": "text"},
                                    "step": {"type": "text"},
                                }
                            },
                        }
                    },
                    "schemaVersion": {"type": "text"},
                    "additionalProperty": {
                        "properties": {
                            "@type": {"type": "keyword"},
                            "name": {"type": "text", "copy_to": ["all"]},
                            "value": {"type": "text", "copy_to": ["all"]},
                            "unitText": {"type": "text"},
                            "propertyID": {"type": "keyword", "copy_to": ["all"]},
                        }
                    },
                }
            },
            "featureList": {
                "properties": {
                    "name": {
                        "type": "keyword",
                        "normalizer": "keyword_lowercase_normalizer",
                        "copy_to": ["all"],
                        "fields": {"raw": {"type": "keyword"}},
                    },
                    "url": {"type": "text", "copy_to": ["all"]},
                    "inDefinedTermSet": {"type": "text", "copy_to": ["all"]},
                }
            },
            "funding": {
                "properties": {
                    "@type": {"type": "keyword"},
                    "identifier": {"type": "text", "analyzer": "nde_analyzer", "copy_to": ["all"]},
                    "url": {"type": "text", "copy_to": ["all"]},
                    "name": {"type": "keyword", "normalizer": "keyword_lowercase_normalizer", "copy_to": ["all"]},
                    "endDate": {"type": "date"},
                    "startDate": {"type": "date"},
                    "projectNumSplit": {
                        "properties": {
                            "applTypeCode": {"type": "text", "copy_to": ["all"]},
                            "activityCode": {"type": "text", "copy_to": ["all"]},
                            "icCode": {"type": "text", "copy_to": ["all"]},
                            "serialNum": {"type": "text", "copy_to": ["all"]},
                            "supportYear": {"type": "text", "copy_to": ["all"]},
                            "fullSupportYear": {"type": "text", "copy_to": ["all"]},
                            "suffixCode": {"type": "text", "copy_to": ["all"]},
                        }
                    },
                    "isBasedOn": {
                        "properties": {
                            "identifier": {"type": "text", "copy_to": ["all"]},
                        }
                    },
                    "funder": {
                        "properties": {
                            "@type": {"type": "keyword"},
                            "alternateName": {"type": "keyword", "copy_to": ["all"]},
                            "class": {"type": "keyword"},
                            "description": {"type": "text", "copy_to": ["all"]},
                            "identifier": {"type": "text", "copy_to": ["all"]},
                            "name": {
                                "type": "keyword",
                                "normalizer": "keyword_lowercase_normalizer",
                                "copy_to": ["all"],
                                "fields": {"raw": {"type": "keyword"}},
                            },
                            "parentOrganization": {"type": "keyword", "copy_to": ["all"]},
                            "role": {"type": "keyword"},
                            "url": {"type": "text", "copy_to": ["all"]},
                            "employee": {
                                "properties": {
                                    "givenName": {"type": "text", "copy_to": ["all"]},
                                    "familyName": {"type": "text", "copy_to": ["all"]},
                                    "name": {
                                        "type": "keyword",
                                        "normalizer": "keyword_lowercase_normalizer",
                                        "copy_to": ["all"],
                                    },
                                }
                            },
                        },
                    },
                }
            },
            "genre": {"type": "keyword"},
            "hasAPI": {"type": "boolean"},
            "hasDownload": {"type": "text"},
            "hasPart": {
                "properties": {
                    "@id": {
                        "type": "text",
                        "fields": {"keyword": {"type": "keyword", "ignore_above": 256}},
                    },
                    "@type": {
                        "type": "text",
                        "fields": {"keyword": {"type": "keyword", "ignore_above": 256}},
                    },
                    "additionalType": defined_term_mapping,
                    "author": {
                        "properties": {
                            "@type": {"type": "text"},
                            "familyName": {"type": "text", "copy_to": ["all"]},
                            "givenName": {"type": "text", "copy_to": ["all"]},
                            "name": {"type": "text", "copy_to": ["all"]},
                        }
                    },
                    "datePublished": {"type": "date"},
                    "encodingFormat": {"type": "text"},
                    "fromPMID": {"type": "boolean"},
                    "identifier": {"type": "keyword", "copy_to": ["all"]},
                    "journalName": {"type": "keyword", "copy_to": ["all"]},
                    "name": {"type": "text", "copy_to": ["all"]},
                    "pmid": {"type": "text", "copy_to": ["all"]},
                    "sameAs": {"type": "keyword", "copy_to": ["all"]},
                    "url": {"type": "text"},
                }
            },
            "healthCondition": {
                "properties": {
                    "@type": {"type": "keyword"},
                    "identifier": {"type": "text", "copy_to": ["all"]},
                    "inDefinedTermSet": {"type": "text", "copy_to": ["all"]},
                    "name": {
                        "type": "keyword",
                        "normalizer": "keyword_lowercase_normalizer",
                        "copy_to": ["all"],
                        "fields": {"raw": {"type": "keyword"}},
                    },
                    "url": {"type": "text", "copy_to": ["all"]},
                    "alternateName": {
                        "type": "keyword",
                        "normalizer": "keyword_lowercase_normalizer",
                        "copy_to": ["all"],
                    },
                    "originalName": {
                        "type": "keyword",
                        "normalizer": "keyword_lowercase_normalizer",
                        "copy_to": ["all"],
                    },
                    "isCurated": {"type": "boolean"},
                    "fromEXTRACT": {"type": "boolean"},
                    "fromPMID": {"type": "boolean"},
                    "curatedBy": {
                        "properties": {
                            "name": {"type": "keyword", "copy_to": ["all"]},
                            "url": {"type": "text", "copy_to": ["all"]},
                            "dateModified": {"type": "date"},
                        }
                    },
                    "sameAs": {
                        "properties": {
                            "identifier": {"type": "text", "copy_to": ["all"]},
                            "name": {
                                "type": "keyword",
                                "normalizer": "keyword_lowercase_normalizer",
                                "copy_to": ["all"],
                            },
                            "url": {"type": "text", "copy_to": ["all"]},
                        }
                    },
                }
            },
            "identifier": {"type": "text", "copy_to": ["all"]},
            "input": {
                "properties": {
                    "@type": {"type": "keyword"},
                    "description": {"type": "text"},
                    "identifier": {"type": "keyword", "copy_to": ["all"]},
                    "name": {
                        "type": "keyword",
                        "normalizer": "keyword_lowercase_normalizer",
                        "copy_to": ["all"],
                        "fields": {"raw": {"type": "keyword"}},
                    },
                    "encodingFormat": {
                        "properties": {
                            "name": {
                                "type": "keyword",
                                "normalizer": "keyword_lowercase_normalizer",
                                "copy_to": ["all"],
                            },
                            "url": {"type": "text"},
                        }
                    },
                    "inDefinedTermSet": {"type": "keyword", "copy_to": ["all"]},
                },
            },
            "includedInDataCatalog": {
                "properties": {
                    "@type": {"type": "text"},
                    "archivedAt": {"type": "text", "copy_to": ["all"]},
                    "identifier": {"type": "keyword", "copy_to": ["all"]},
                    "name": {"type": "keyword", "copy_to": ["all"]},
                    "url": {"type": "text"},
                    "versionDate": {"type": "date"},
                }
            },
            "inLanguage": {
                "properties": {
                    "@type": {
                        "type": "text",
                        "fields": {"keyword": {"type": "keyword", "ignore_above": 256}},
                    },
                    "alternateName": {
                        "type": "text",
                        "fields": {"keyword": {"type": "keyword", "ignore_above": 256}},
                    },
                    "name": {
                        "type": "text",
                        "fields": {"keyword": {"type": "keyword", "ignore_above": 256}},
                    },
                }
            },
            "infectiousAgent": {
                "properties": {
                    "@type": {"type": "keyword"},
                    "identifier": {"type": "keyword", "copy_to": ["all"]},
                    "inDefinedTermSet": {"type": "text", "copy_to": ["all"]},
                    "name": {"type": "keyword", "normalizer": "keyword_lowercase_normalizer", "copy_to": ["all"]},
                    "url": {"type": "text", "copy_to": ["all"]},
                    "alternateName": {
                        "type": "keyword",
                        "normalizer": "keyword_lowercase_normalizer",
                        "copy_to": ["all"],
                    },
                    "originalName": {
                        "type": "keyword",
                        "normalizer": "keyword_lowercase_normalizer",
                        "copy_to": ["all"],
                    },
                    "commonName": {"type": "keyword", "normalizer": "keyword_lowercase_normalizer", "copy_to": ["all"]},
                    "displayName": {
                        "type": "keyword",
                        "normalizer": "keyword_lowercase_normalizer",
                        "copy_to": ["all"],
                        "fields": {"raw": {"type": "keyword"}},
                    },
                    "isCurated": {"type": "boolean"},
                    "fromEXTRACT": {"type": "boolean"},
                    "fromPMID": {"type": "boolean"},
                    "classification": {
                        "type": "keyword",
                        "normalizer": "keyword_lowercase_normalizer",
                        "copy_to": ["all"],
                    },
                    "curatedBy": {
                        "properties": {
                            "name": {"type": "keyword", "copy_to": ["all"]},
                            "url": {"type": "text", "copy_to": ["all"]},
                            "dateModified": {"type": "date"},
                        }
                    },
                }
            },
            "interactionStatistic": {
                "properties": {
                    "@type": {"type": "text"},
                    "endTime": {"type": "date"},
                    "fromMDC": {"type": "boolean"},
                    "interactionType": {
                        "properties": {
                            "@type": {"type": "keyword"},
                            "name": {"type": "keyword"},
                            "url": {"type": "keyword"},
                        }
                    },
                    "name": {"type": "keyword"},
                    "owner": {
                        "properties": {
                            "@type": {"type": "keyword"},
                            "name": {"type": "keyword"},
                            "parentOrganization": {"type": "keyword"},
                        }
                    },
                    "userInteractionCount": {"type": "unsigned_long"},
                }
            },
            "isAccessibleForFree": {"type": "boolean"},
            "isBasedOn": {
                "properties": {
                    "@type": {"type": "keyword"},
                    "abstract": {"type": "text"},
                    "actionProcess": {
                        "properties": {
                            "@type": {"type": "keyword"},
                            "step": {"type": "text"},
                        }
                    },
                    "additionalType": defined_term_mapping,
                    "author": {
                        "properties": {
                            "@type": {"type": "text"},
                            "familyName": {"type": "text", "copy_to": ["all"]},
                            "givenName": {"type": "text", "copy_to": ["all"]},
                            "name": {"type": "text", "copy_to": ["all"]},
                        }
                    },
                    "citation": {"type": "text"},
                    "datePublished": {"type": "date"},
                    "description": {"type": "text", "analyzer": "nde_analyzer"},
                    "disambiguatingDescription": {
                        "type": "text",
                        "analyzer": "nde_analyzer",
                        "copy_to": ["all"],
                    },
                    "doi": {"type": "text", "copy_to": ["all"]},
                    "fromPMID": {"type": "boolean"},
                    "identifier": {"type": "text", "copy_to": ["all"]},
                    "includedInDataCatalog": {
                        "properties": {
                            "@type": {"type": "text"},
                            "name": {"type": "keyword", "copy_to": ["all"]},
                            "url": {"type": "text"},
                            "versionDate": {"type": "date"},
                        }
                    },
                    "journalName": {"type": "keyword", "copy_to": ["all"]},
                    "name": {"type": "text", "analyzer": "nde_analyzer"},
                    "pmid": {"type": "text", "copy_to": ["all"]},
                    "url": {"type": "text"},
                }
            },
            "isBasisFor": {
                "properties": {
                    "@type": {"type": "keyword"},
                    "author": {
                        "properties": {
                            "@type": {"type": "text"},
                            "familyName": {"type": "text", "copy_to": ["all"]},
                            "givenName": {"type": "text", "copy_to": ["all"]},
                            "name": {"type": "text", "copy_to": ["all"]},
                        }
                    },
                    "datePublished": {"type": "date"},
                    "fromPMID": {"type": "boolean"},
                    "identifier": {"type": "text", "copy_to": ["all"]},
                    "journalName": {"type": "keyword", "copy_to": ["all"]},
                    "name": {"type": "text", "copy_to": ["all"]},
                    "pmid": {"type": "text", "copy_to": ["all"]},
                    "url": {"type": "text"},
                }
            },
            "isPartOf": {
                "properties": {
                    "@id": {
                        "type": "text",
                        "fields": {"keyword": {"type": "keyword", "ignore_above": 256}},
                    },
                    "@type": {
                        "type": "text",
                        "fields": {"keyword": {"type": "keyword", "ignore_above": 256}},
                    },
                    "alternateName": {"type": "text", "copy_to": ["all"]},
                    "author": {
                        "properties": {
                            "@type": {"type": "text"},
                            "familyName": {"type": "text", "copy_to": ["all"]},
                            "givenName": {"type": "text", "copy_to": ["all"]},
                            "name": {"type": "text", "copy_to": ["all"]},
                        }
                    },
                    "datePublished": {"type": "date"},
                    "fromPMID": {"type": "boolean"},
                    "identifier": {"type": "keyword", "copy_to": ["all"], "normalizer": "keyword_lowercase_normalizer"},
                    "journalName": {"type": "keyword", "copy_to": ["all"]},
                    "name": {"type": "text", "copy_to": ["all"]},
                    "pmid": {"type": "text", "copy_to": ["all"]},
                    "url": {"type": "text"},
                }
            },
            "isRelatedTo": {
                "properties": {
                    "@type": {
                        "type": "text",
                        "fields": {"keyword": {"type": "keyword", "ignore_above": 256}},
                    },
                    "citation": {
                        "properties": {
                            "pmid": {"type": "text", "copy_to": ["all"]},
                            "url": {"type": "text"},
                        }
                    },
                    "name": {"type": "text", "analyzer": "nde_analyzer", "copy_to": ["all"]},
                    "identifier": {"type": "keyword", "copy_to": ["all"], "normalizer": "keyword_lowercase_normalizer"},
                    "includedInDataCatalog": {
                        "properties": {
                            "@type": {"type": "text"},
                            "name": {"type": "keyword", "copy_to": ["all"]},
                            "url": {"type": "text"},
                            "versionDate": {"type": "date"},
                        }
                    },
                    "hasPart": {
                        "properties": {
                            "@type": {"type": "text"},
                            "identifier": {
                                "type": "keyword",
                                "copy_to": ["all"],
                                "normalizer": "keyword_lowercase_normalizer",
                            },
                        }
                    },
                    "relationship": {"type": "text", "copy_to": ["all"]},
                    "url": {"type": "text"},
                }
            },
            "isSimilarTo": {
                "properties": {
                    "@type": {
                        "type": "text",
                        "fields": {"keyword": {"type": "keyword", "ignore_above": 256}},
                    },
                    "name": {"type": "text", "analyzer": "nde_analyzer", "copy_to": ["all"]},
                    "identifier": {"type": "keyword", "copy_to": ["all"], "normalizer": "keyword_lowercase_normalizer"},
                    "includedInDataCatalog": {
                        "properties": {
                            "@type": {"type": "text"},
                            "name": {"type": "keyword", "copy_to": ["all"]},
                            "url": {"type": "text"},
                            "versionDate": {"type": "date"},
                        }
                    },
                    "relationship": {"type": "keyword", "copy_to": ["all"]},
                }
            },
            "keywords": {"type": "keyword", "normalizer": "keyword_lowercase_normalizer", "copy_to": ["all"]},
            "license": {"type": "text"},
            "measurementTechnique": {
                "properties": {
                    "@type": {"type": "text"},
                    "description": {"type": "text"},
                    "identifier": {"type": "text", "copy_to": ["all"]},
                    "inDefinedTermSet": {"type": "text", "copy_to": ["all"]},
                    "name": {
                        "type": "keyword",
                        "normalizer": "keyword_lowercase_normalizer",
                        "copy_to": ["all"],
                        "fields": {"raw": {"type": "keyword"}},
                    },
                    "url": {"type": "text", "copy_to": ["all"]},
                }
            },
            "marginOfError": {
                "properties": {
                    "@type": {"type": "keyword"},
                    "maxValue": {"type": "double"},
                    "minValue": {"type": "double"},
                    "name": {"type": "keyword", "copy_to": ["all"]},
                    "unitCode": {"type": "keyword"},
                    "unitText": {"type": "keyword"},
                    "value": {"type": "double"},
                }
            },
            "measuredProperty": defined_term_mapping,
            "measurementDenominator": statistical_variable_mapping,
            "measurementMethod": defined_term_mapping,
            "measurementQualifier": {"type": "text", "analyzer": "nde_analyzer", "copy_to": ["all"]},
            "mainEntityOfPage": {"type": "text"},
            "metadata_score": {"type": "float"},
            "name": {
                "type": "text",
                "analyzer": "nde_analyzer",
                "copy_to": ["all"],
                "fields": {
                    "phrase_suggester": {"type": "text", "analyzer": "phrase_suggester"},
                    "raw": {"type": "keyword"},
                },
            },
            "nctid": {"type": "keyword", "copy_to": ["all"]},
            "observationAbout": defined_term_mapping,
            "observationDate": {"type": "date"},
            "observationPeriod": {"type": "text", "copy_to": ["all"]},
            "observationType": defined_term_mapping,
            "operatingSystem": {
                "type": "keyword",
                "normalizer": "keyword_lowercase_normalizer",
                "copy_to": ["all"],
                "fields": {"raw": {"type": "keyword"}},
            },
            "output": {
                "properties": {
                    "@type": {"type": "keyword"},
                    "identifier": {"type": "keyword", "copy_to": ["all"]},
                    "name": {
                        "type": "keyword",
                        "normalizer": "keyword_lowercase_normalizer",
                        "copy_to": ["all"],
                        "fields": {"raw": {"type": "keyword"}},
                    },
                    "encodingFormat": {
                        "properties": {
                            "name": {
                                "type": "keyword",
                                "normalizer": "keyword_lowercase_normalizer",
                                "copy_to": ["all"],
                            },
                            "url": {"type": "text"},
                        }
                    },
                    "inDefinedTermSet": {"type": "keyword", "copy_to": ["all"]},
                },
            },
            "processorRequirements": {"type": "text", "copy_to": ["all"]},
            "programmingLanguage": {
                "type": "keyword",
                "normalizer": "keyword_lowercase_normalizer",
                "copy_to": ["all"],
                "fields": {"raw": {"type": "keyword"}},
            },
            "publishingPrinciples": creative_work_mapping,
            "relationship": {"type": "text", "copy_to": ["all"]},
            "sameAs": {
                "type": "text",
                "fields": {"keyword": {"type": "keyword", "ignore_above": 256}},
            },
            "sample": {
                "properties": {
                    "@type": {"type": "keyword"},
                    "aggregateElement": {
                        "properties": {
                            "@type": {"type": "keyword"},
                            "additionalType": {"type": "keyword", "copy_to": ["all"]},
                            "additionalProperty": defined_term_mapping,
                            "associatedGenotype": {"type": "keyword", "copy_to": ["all"]},
                            "associatedPhenotype": {
                                "properties": {
                                    "@type": {"type": "keyword"},
                                    "identifier": {"type": "text", "copy_to": ["all"]},
                                    "name": {"type": "keyword", "copy_to": ["all"]},
                                    "unitText": {"type": "text"},
                                    "url": {"type": "keyword"},
                                    "value": {"type": "double"},
                                    "minValue": {"type": "double"},
                                    "maxValue": {"type": "double"},
                                }
                            },
                            "anatomicalStructure": {
                                "properties": {
                                    "@type": {"type": "keyword"},
                                    "identifier": {"type": "text", "copy_to": ["all"]},
                                    "name": {"type": "keyword", "copy_to": ["all"]},
                                    "url": {"type": "keyword"},
                                }
                            },
                            "anatomicalSystem": {
                                "properties": {
                                    "@type": {"type": "keyword"},
                                    "identifier": {"type": "text", "copy_to": ["all"]},
                                    "name": {"type": "keyword", "copy_to": ["all"]},
                                    "url": {"type": "keyword"},
                                }
                            },
                            "cellType": {
                                "properties": {
                                    "@type": {"type": "keyword"},
                                    "identifier": {"type": "text", "copy_to": ["all"]},
                                    "name": {"type": "keyword", "copy_to": ["all"]},
                                    "url": {"type": "keyword"},
                                }
                            },
                            "collectionMethod": {"type": "text"},
                            "dateCollected": {"type": "date"},
                            "dateProcessed": {"type": "date"},
                            "developmentalStage": {
                                "properties": {
                                    "@type": {"type": "keyword"},
                                    "maxValue": {"type": "double"},
                                    "minValue": {"type": "double"},
                                    "name": {"type": "text"},
                                    "unitCode": {"type": "keyword"},
                                    "unitText": {"type": "text"},
                                    "value": {"type": "double"},
                                }
                            },
                            "experimentalPurpose": {"type": "text"},
                            "healthCondition": {
                                "properties": {
                                    "@type": {"type": "keyword"},
                                    "identifier": {"type": "text", "copy_to": ["all"]},
                                    "inDefinedTermSet": {"type": "text", "copy_to": ["all"]},
                                    "name": {
                                        "type": "keyword",
                                        "normalizer": "keyword_lowercase_normalizer",
                                        "copy_to": ["all"],
                                        "fields": {"raw": {"type": "keyword"}},
                                    },
                                    "url": {"type": "text", "copy_to": ["all"]},
                                    "alternateName": {
                                        "type": "keyword",
                                        "normalizer": "keyword_lowercase_normalizer",
                                        "copy_to": ["all"],
                                    },
                                    "originalName": {
                                        "type": "keyword",
                                        "normalizer": "keyword_lowercase_normalizer",
                                        "copy_to": ["all"],
                                    },
                                    "isCurated": {"type": "boolean"},
                                    "fromEXTRACT": {"type": "boolean"},
                                    "fromPMID": {"type": "boolean"},
                                    "curatedBy": {
                                        "properties": {
                                            "name": {"type": "keyword", "copy_to": ["all"]},
                                            "url": {"type": "text", "copy_to": ["all"]},
                                            "dateModified": {"type": "date"},
                                        }
                                    },
                                    "sameAs": {
                                        "properties": {
                                            "identifier": {"type": "text", "copy_to": ["all"]},
                                            "name": {
                                                "type": "keyword",
                                                "normalizer": "keyword_lowercase_normalizer",
                                                "copy_to": ["all"],
                                            },
                                            "url": {"type": "text", "copy_to": ["all"]},
                                        }
                                    },
                                }
                            },
                            "identifier": {"type": "text", "copy_to": ["all"]},
                            "infectiousAgent": {
                                "properties": {
                                    "@type": {"type": "keyword"},
                                    "identifier": {"type": "keyword", "copy_to": ["all"]},
                                    "inDefinedTermSet": {"type": "text", "copy_to": ["all"]},
                                    "name": {
                                        "type": "keyword",
                                        "normalizer": "keyword_lowercase_normalizer",
                                        "copy_to": ["all"],
                                    },
                                    "url": {"type": "text", "copy_to": ["all"]},
                                    "alternateName": {
                                        "type": "keyword",
                                        "normalizer": "keyword_lowercase_normalizer",
                                        "copy_to": ["all"],
                                    },
                                    "originalName": {
                                        "type": "keyword",
                                        "normalizer": "keyword_lowercase_normalizer",
                                        "copy_to": ["all"],
                                    },
                                    "commonName": {
                                        "type": "keyword",
                                        "normalizer": "keyword_lowercase_normalizer",
                                        "copy_to": ["all"],
                                    },
                                    "displayName": {
                                        "type": "keyword",
                                        "normalizer": "keyword_lowercase_normalizer",
                                        "copy_to": ["all"],
                                        "fields": {"raw": {"type": "keyword"}},
                                    },
                                    "isCurated": {"type": "boolean"},
                                    "fromEXTRACT": {"type": "boolean"},
                                    "fromPMID": {"type": "boolean"},
                                    "classification": {
                                        "type": "keyword",
                                        "normalizer": "keyword_lowercase_normalizer",
                                        "copy_to": ["all"],
                                    },
                                    "curatedBy": {
                                        "properties": {
                                            "name": {"type": "keyword", "copy_to": ["all"]},
                                            "url": {"type": "text", "copy_to": ["all"]},
                                            "dateModified": {"type": "date"},
                                        }
                                    },
                                }
                            },
                            "instrument": {
                                "properties": {
                                    "identifier": {"type": "text", "copy_to": ["all"]},
                                    "name": {"type": "keyword", "copy_to": ["all"]},
                                    "url": {"type": "keyword"},
                                }
                            },
                            "sampleAvailability": {"type": "boolean"},
                            "sampleQuantity": {
                                "properties": {
                                    "@type": {"type": "keyword"},
                                    "maxValue": {"type": "double"},
                                    "minValue": {"type": "double"},
                                    "name": {"type": "text"},
                                    "unitText": {"type": "text"},
                                    "value": {"type": "double"},
                                }
                            },
                            "sampleState": {"type": "text"},
                            "sampleStorageTemperature": {
                                "properties": {
                                    "maxValue": {"type": "double"},
                                    "minValue": {"type": "double"},
                                    "name": {"type": "text"},
                                    "unitText": {"type": "text"},
                                    "value": {"type": "integer"},
                                }
                            },
                            "sampleType": {
                                "properties": {
                                    "@type": {"type": "keyword"},
                                    "name": {"type": "keyword", "copy_to": ["all"]},
                                    "url": {"type": "text", "copy_to": ["all"]},
                                }
                            },
                            "sex": {"type": "keyword", "copy_to": ["all"]},
                            "url": {"type": "text", "copy_to": ["all"]},
                        },
                    },
                    "itemListElement": {
                        "properties": {
                            "@type": {"type": "keyword"},
                            "identifier": {"type": "text"},
                            "url": {"type": "text"},
                        }
                    },
                    "numberOfItems": {
                        "properties": {
                            "@type": {"type": "keyword"},
                            "maxValue": {"type": "double"},
                            "minValue": {"type": "double"},
                            "unitText": {"type": "text"},
                            "value": {"type": "integer"},
                        }
                    },
                    "additionalType": {"type": "keyword", "copy_to": ["all"]},
                    "additionalProperty": defined_term_mapping,
                    "associatedGenotype": {"type": "keyword", "copy_to": ["all"]},
                    "associatedPhenotype": {
                        "properties": {
                            "@type": {"type": "keyword"},
                            "identifier": {"type": "text", "copy_to": ["all"]},
                            "name": {"type": "keyword", "copy_to": ["all"]},
                            "unitText": {"type": "text"},
                            "url": {"type": "keyword"},
                            "value": {"type": "double"},
                            "minValue": {"type": "double"},
                            "maxValue": {"type": "double"},
                        }
                    },
                    "anatomicalStructure": {
                        "properties": {
                            "@type": {"type": "keyword"},
                            "identifier": {"type": "text", "copy_to": ["all"]},
                            "name": {"type": "keyword", "copy_to": ["all"]},
                            "url": {"type": "keyword"},
                        }
                    },
                    "anatomicalSystem": {
                        "properties": {
                            "@type": {"type": "keyword"},
                            "identifier": {"type": "text", "copy_to": ["all"]},
                            "name": {"type": "keyword", "copy_to": ["all"]},
                            "url": {"type": "keyword"},
                        }
                    },
                    "cellType": {
                        "properties": {
                            "@type": {"type": "keyword"},
                            "identifier": {"type": "text", "copy_to": ["all"]},
                            "name": {"type": "keyword", "copy_to": ["all"]},
                            "url": {"type": "keyword"},
                        }
                    },
                    "collectionMethod": {"type": "text"},
                    "dateCollected": {"type": "date"},
                    "dateProcessed": {"type": "date"},
                    "developmentalStage": {
                        "properties": {
                            "@type": {"type": "keyword"},
                            "maxValue": {"type": "double"},
                            "minValue": {"type": "double"},
                            "name": {"type": "text"},
                            "unitCode": {"type": "keyword"},
                            "unitText": {"type": "text"},
                            "value": {"type": "double"},
                        }
                    },
                    "experimentalPurpose": {"type": "text"},
                    "identifier": {"type": "text", "copy_to": ["all"]},
                    "instrument": {
                        "properties": {
                            "identifier": {"type": "text", "copy_to": ["all"]},
                            "name": {"type": "keyword", "copy_to": ["all"]},
                            "url": {"type": "keyword"},
                        }
                    },
                    "sampleAvailability": {"type": "boolean"},
                    "sampleProcess": {"type": "text", "copy_to": ["all"]},
                    "sampleQuantity": {
                        "properties": {
                            "@type": {"type": "keyword"},
                            "maxValue": {"type": "double"},
                            "minValue": {"type": "double"},
                            "name": {"type": "text"},
                            "unitText": {"type": "text"},
                            "value": {"type": "double"},
                        }
                    },
                    "sampleState": {"type": "text"},
                    "sampleStorageTemperature": {
                        "properties": {
                            "maxValue": {"type": "double"},
                            "minValue": {"type": "double"},
                            "name": {"type": "text"},
                            "unitText": {"type": "text"},
                            "value": {"type": "integer"},
                        }
                    },
                    "sampleType": {
                        "properties": {
                            "@type": {"type": "keyword"},
                            "name": {"type": "keyword", "copy_to": ["all"]},
                            "url": {"type": "text", "copy_to": ["all"]},
                        }
                    },
                    "sex": {"type": "keyword", "copy_to": ["all"]},
                    "url": {"type": "text", "copy_to": ["all"]},
                }
            },
            "semanticMapping": semantic_triple_mapping,
            "sdPublisher": {
                "properties": {
                    "@type": {"type": "keyword", "copy_to": ["all"]},
                    "identifier": {"type": "keyword", "copy_to": ["all"]},
                    "name": {"type": "keyword", "copy_to": ["all"]},
                    "url": {"type": "keyword"},
                }
            },
            "softwareAddOn": {
                "properties": {
                    "identifier": {"type": "text", "copy_to": ["all"]},
                    "url": {"type": "text"},
                }
            },
            "softwareHelp": {
                "properties": {
                    "name": {"type": "text", "copy_to": ["all"]},
                    "url": {"type": "text", "copy_to": ["all"]},
                }
            },
            "softwareRequirements": {"type": "text", "analyzer": "nde_analyzer", "copy_to": ["all"]},
            "softwareVersion": {"type": "text", "copy_to": ["all"]},
            "sourceInfo": {
                "properties": {
                    "name": {"type": "text"},
                    "description": {"type": "text"},
                    "schema": {"properties": {"field": {"type": "text"}}},
                    "url": {"type": "text"},
                    "identifier": {"type": "text"},
                }
            },
            "sourceOrganization": {
                "properties": {
                    "@type": {"type": "keyword"},
                    "alternateName": {
                        "type": "keyword",
                        "normalizer": "keyword_lowercase_normalizer",
                        "copy_to": ["all"],
                    },
                    "name": {
                        "type": "keyword",
                        "normalizer": "keyword_lowercase_normalizer",
                        "copy_to": ["all"],
                        "fields": {"raw": {"type": "keyword"}},
                    },
                    "description": {"type": "text"},
                    "parentOrganization": {"type": "keyword", "copy_to": ["all"]},
                    "url": {"type": "text"},
                }
            },
            "spatialCoverage": {
                "properties": {
                    "@type": {
                        "type": "text",
                        "fields": {"keyword": {"type": "keyword", "ignore_above": 256}},
                    },
                    "administrativeType": {"type": "keyword"},
                    "locationType": {"type": "keyword"},
                    "geo": {
                        "properties": {
                            "@type": {
                                "type": "text",
                                "fields": {"keyword": {"type": "keyword", "ignore_above": 256}},
                            },
                            "latitude": {"type": "float"},
                            "longitude": {"type": "float"},
                        }
                    },
                    # copy_to: free-text search finds records by place name, as it did
                    # for Sample locationOfOrigin / itemLocation names.
                    "name": {
                        "type": "text",
                        "fields": {"keyword": {"type": "keyword", "ignore_above": 256}},
                        "copy_to": ["all"],
                    },
                    "identifier": {
                        "type": "text",
                        "fields": {"keyword": {"type": "keyword", "ignore_above": 256}},
                    },
                }
            },
            "species": {
                "properties": {
                    "@type": {"type": "keyword"},
                    "additionalType": {
                        "properties": {
                            "name": {"type": "keyword", "copy_to": ["all"]},
                            "url": {"type": "text"},
                        }
                    },
                    "alternateName": {
                        "type": "keyword",
                        "normalizer": "keyword_lowercase_normalizer",
                        "copy_to": ["all"],
                    },
                    "classification": {
                        "type": "keyword",
                        "normalizer": "keyword_lowercase_normalizer",
                        "copy_to": ["all"],
                    },
                    "commonName": {
                        "type": "keyword",
                        "normalizer": "keyword_lowercase_normalizer",
                        "copy_to": ["all"],
                    },
                    "curatedBy": {
                        "properties": {
                            "name": {"type": "keyword", "copy_to": ["all"]},
                            "url": {"type": "text", "copy_to": ["all"]},
                            "dateModified": {"type": "date"},
                        }
                    },
                    "displayName": {
                        "type": "keyword",
                        "normalizer": "keyword_lowercase_normalizer",
                        "copy_to": ["all"],
                        "fields": {"raw": {"type": "keyword"}},
                    },
                    "fromEXTRACT": {"type": "boolean"},
                    "fromPMID": {"type": "boolean"},
                    "identifier": {"type": "keyword", "copy_to": ["all"]},
                    "inDefinedTermSet": {"type": "text", "copy_to": ["all"]},
                    "isCurated": {"type": "boolean"},
                    "name": {
                        "type": "keyword",
                        "normalizer": "keyword_lowercase_normalizer",
                        "copy_to": ["all"],
                    },
                    "originalName": {
                        "type": "keyword",
                        "normalizer": "keyword_lowercase_normalizer",
                        "copy_to": ["all"],
                    },
                    "url": {"type": "text", "copy_to": ["all"]},
                }
            },
            "subjectOf": creative_work_mapping,
            "temporalCoverage": {
                "properties": {
                    "@type": {"type": "text"},
                    "duration": {"type": "text", "copy_to": ["all"]},
                    "endDate": {"type": "date"},
                    "name": {"type": "text"},
                    "startDate": {"type": "date"},
                    "temporalType": {"type": "text"},
                }
            },
            "thumbnailUrl": {
                "type": "text",
                "fields": {"keyword": {"type": "keyword", "ignore_above": 256}},
            },
            "topicCategory": {
                "properties": {
                    "@type": {"type": "text"},
                    "curatedBy": {
                        "properties": {
                            "dateModified": {"type": "date"},
                            "name": {"type": "text", "copy_to": ["all"]},
                            "url": {"type": "text", "copy_to": ["all"]},
                        }
                    },
                    "description": {"type": "text", "copy_to": ["all"]},
                    "identifier": {"type": "keyword", "copy_to": ["all"]},
                    "inDefinedTermSet": {"type": "text", "copy_to": ["all"]},
                    "name": {
                        "type": "keyword",
                        "normalizer": "keyword_lowercase_normalizer",
                        "copy_to": ["all"],
                        "fields": {"raw": {"type": "keyword"}},
                    },
                    "url": {"type": "keyword", "copy_to": ["all"]},
                }
            },
            "unitCode": {"type": "keyword", "copy_to": ["all"]},
            "unitText": {"type": "keyword", "copy_to": ["all"]},
            "url": {"type": "text", "copy_to": ["all"]},
            "usageInfo": {
                "properties": {
                    "@type": {"type": "keyword"},
                    "description": {"type": "text", "analyzer": "nde_analyzer", "copy_to": ["all"]},
                    "name": {"type": "text", "analyzer": "nde_analyzer", "copy_to": ["all"]},
                    "url": {"type": "text", "copy_to": ["all"]},
                }
            },
            "value": {"type": "double"},
            "valueReference": defined_term_mapping,
            "variableMeasured": {
                "properties": {
                    "@type": {"type": "keyword", "copy_to": ["all"]},
                    "additionalType": {"type": "keyword", "copy_to": ["all"]},
                    "alternateName": {
                        "type": "keyword",
                        "normalizer": "keyword_lowercase_normalizer",
                        "copy_to": ["all"],
                    },
                    "constraintProperty": {"type": "keyword", "copy_to": ["all"]},
                    "curatedBy": {
                        "properties": {
                            "name": {"type": "keyword", "copy_to": ["all"]},
                            "url": {"type": "text", "copy_to": ["all"]},
                            "dateModified": {"type": "date"},
                        }
                    },
                    "description": {"type": "text"},
                    "fromEXTRACT": {"type": "boolean"},
                    "fromPMID": {"type": "boolean"},
                    "identifier": {"type": "text", "copy_to": ["all"]},
                    "inDefinedTermSet": {"type": "text", "copy_to": ["all"]},
                    "isCurated": {"type": "boolean"},
                    "name": {
                        "type": "keyword",
                        "normalizer": "keyword_lowercase_normalizer",
                        "copy_to": ["all"],
                        "fields": {"raw": {"type": "keyword"}},
                    },
                    "originalName": {
                        "type": "keyword",
                        "normalizer": "keyword_lowercase_normalizer",
                        "copy_to": ["all"],
                    },
                    "populationType": {"type": "keyword", "copy_to": ["all"]},
                    "statType": {"type": "keyword", "copy_to": ["all"]},
                    "url": {"type": "text", "copy_to": ["all"]},
                    "value": {"type": "text", "copy_to": ["all"]},
                }
            },
            "version": {
                "type": "text",
                "fields": {"keyword": {"type": "keyword", "ignore_above": 256}},
            },
        }

        return mapping


class NDESourceSampleUploader(BaseSourceUploader):
    storage_class = IgnoreDuplicatedStorage
    keep_archive = 8

    @nde_upload_wrapper
    def load_data(self, data_folder):
        yield from iter_ndjson(data_folder)

    @classmethod
    def get_mapping(cls):
        mapping = {
            "_meta": {
                "properties": {
                    "completeness": {
                        "properties": {
                            "augmented_recommended_ratio": {"type": "float"},
                            "augmented_required_ratio": {"type": "float"},
                            "recommended_max_score": {"type": "integer"},
                            "recommended_score": {"type": "integer"},
                            "recommended_score_ratio": {"type": "float"},
                            "required_max_score": {"type": "integer"},
                            "required_ratio": {"type": "float"},
                            "required_score": {"type": "integer"},
                            "total_max_score": {"type": "integer"},
                            "total_recommended_augmented": {"type": "integer"},
                            "total_required_augmented": {"type": "integer"},
                            "total_score": {"type": "integer"},
                            "weighted_score": {"type": "float"},
                        }
                    },
                    "lineage": {
                        "type": "nested",
                        "include_in_root": True,
                        "properties": {"taxon": {"type": "integer"}, "parent_taxon": {"type": "integer"}},
                    },
                    "recommended_augmented_fields": {"type": "keyword"},
                    "required_augmented_fields": {"type": "keyword"},
                    "recommended_fields": {"type": "keyword"},
                    "required_fields": {"type": "keyword"},
                }
            },
            "@context": {
                "type": "text",
                "fields": {"keyword": {"type": "keyword", "ignore_above": 256}},
            },
            "@id": {"type": "keyword", "normalizer": "keyword_lowercase_normalizer"},
            "@type": {"type": "keyword", "copy_to": ["all"]},
            "additionalPhenotype": {
                "properties": {
                    "@type": {"type": "keyword"},
                    "identifier": {"type": "text", "copy_to": ["all"]},
                    "name": {"type": "keyword", "copy_to": ["all"]},
                    "url": {"type": "keyword"},
                }
            },
            "additionalProperty": {
                "properties": {
                    "@type": {"type": "keyword"},
                    "name": {"type": "text", "copy_to": ["all"]},
                    "propertyID": {"type": "keyword", "copy_to": ["all"]},
                    "value": {"type": "text", "copy_to": ["all"]},
                }
            },
            "additionalType": {"type": "keyword", "copy_to": ["all"]},
            "all": {
                "type": "text",
                "analyzer": "nde_analyzer",
                "fields": {"keyword": {"type": "keyword", "ignore_above": 256}},
            },
            "alternateIdentifier": {"type": "keyword", "copy_to": ["all"]},
            "alternateName": {"type": "text", "copy_to": ["all"]},
            "anatomicalStructure": {
                "properties": {
                    "@type": {"type": "keyword"},
                    "identifier": {"type": "text", "copy_to": ["all"]},
                    "name": {"type": "keyword", "copy_to": ["all"]},
                    "url": {"type": "keyword"},
                }
            },
            "anatomicalSystem": {
                "properties": {
                    "identifier": {"type": "text", "copy_to": ["all"]},
                    "name": {"type": "keyword", "copy_to": ["all"]},
                    "url": {"type": "keyword"},
                }
            },
            "associatedGenotype": {"type": "keyword", "copy_to": ["all"]},
            "associatedPhenotype": {
                "properties": {
                    "@type": {"type": "keyword"},
                    "identifier": {"type": "text", "copy_to": ["all"]},
                    "name": {"type": "keyword", "copy_to": ["all"]},
                    "unitText": {"type": "text"},
                    "url": {"type": "keyword"},
                    "value": {"type": "double"},
                    "minValue": {"type": "double"},
                    "maxValue": {"type": "double"},
                }
            },
            "author": {
                "properties": {
                    "@type": {"type": "text"},
                    "affiliation": {
                        "properties": {
                            "@type": {"type": "keyword", "copy_to": ["all"]},
                            "name": {"type": "keyword", "copy_to": ["all"]},
                            "sameAs": {"type": "keyword", "copy_to": ["all"]},
                        }
                    },
                    "email": {"type": "text", "copy_to": ["all"]},
                    "familyName": {"type": "text", "copy_to": ["all"]},
                    "givenName": {"type": "text", "copy_to": ["all"]},
                    "identifier": {"type": "text", "copy_to": ["all"]},
                    "name": {"type": "text", "copy_to": ["all"]},
                    "role": {"type": "keyword"},
                    "title": {"type": "text"},
                    "url": {"type": "keyword"},
                }
            },
            "cellType": {
                "properties": {
                    "@type": {"type": "keyword"},
                    "identifier": {"type": "text", "copy_to": ["all"]},
                    "name": {"type": "keyword", "copy_to": ["all"]},
                    "url": {"type": "keyword"},
                }
            },
            "citation": {
                "properties": {
                    "@type": {"type": "keyword"},
                    "abstract": {"type": "text"},
                    "author": {
                        "properties": {
                            "@type": {"type": "text"},
                            "familyName": {"type": "text", "copy_to": ["all"]},
                            "givenName": {"type": "text", "copy_to": ["all"]},
                            "name": {"type": "text", "copy_to": ["all"]},
                        }
                    },
                    "citation": {"type": "text"},
                    "datePublished": {"type": "date"},
                    "description": {"type": "text"},
                    "doi": {"type": "keyword", "copy_to": ["all"]},
                    "fromPMID": {"type": "boolean"},
                    "identifier": {"type": "keyword", "copy_to": ["all"]},
                    "issueNumber": {"type": "text"},
                    "journalName": {"type": "keyword", "copy_to": ["all"]},
                    "journalNameAbbrev": {"type": "keyword", "copy_to": ["all"]},
                    "name": {"type": "text", "analyzer": "nde_analyzer", "copy_to": ["all"]},
                    "pagination": {"type": "text"},
                    "pmid": {"type": "text", "copy_to": ["all"]},
                    "url": {"type": "keyword"},
                    "volumeNumber": {"type": "text"},
                }
            },
            "citedBy": {
                "properties": {
                    "@type": {"type": "keyword"},
                    "abstract": {"type": "text"},
                    "author": {
                        "properties": {
                            "@type": {"type": "text"},
                            "familyName": {"type": "text", "copy_to": ["all"]},
                            "givenName": {"type": "text", "copy_to": ["all"]},
                            "name": {"type": "text", "copy_to": ["all"]},
                        }
                    },
                    "citation": {"type": "text"},
                    "datePublished": {"type": "date"},
                    "description": {"type": "text"},
                    "doi": {"type": "keyword", "copy_to": ["all"]},
                    "fromPMID": {"type": "boolean"},
                    "identifier": {"type": "keyword", "copy_to": ["all"]},
                    "issueNumber": {"type": "text"},
                    "journalName": {"type": "keyword", "copy_to": ["all"]},
                    "journalNameAbbrev": {"type": "keyword", "copy_to": ["all"]},
                    "name": {"type": "text", "analyzer": "nde_analyzer", "copy_to": ["all"]},
                    "pagination": {"type": "text"},
                    "pmid": {"type": "text", "copy_to": ["all"]},
                    "url": {"type": "keyword"},
                    "volumeNumber": {"type": "text"},
                }
            },
            "collectionMethod": {"type": "text"},
            "collectionSize": {
                "properties": {
                    "@type": {"type": "keyword"},
                    "maxValue": {"type": "double"},
                    "minValue": {"type": "double"},
                    "unitText": {"type": "keyword"},
                    "value": {"type": "integer"},
                }
            },
            "collector": {
                "properties": {
                    "@type": {"type": "text"},
                    "familyName": {"type": "text", "copy_to": ["all"]},
                    "givenName": {"type": "text", "copy_to": ["all"]},
                    "name": {"type": "text", "copy_to": ["all"]},
                }
            },
            "contributor": {
                "properties": {
                    "@type": {"type": "text"},
                    "familyName": {"type": "text", "copy_to": ["all"]},
                    "givenName": {"type": "text", "copy_to": ["all"]},
                    "name": {"type": "text", "copy_to": ["all"]},
                }
            },
            "conditionsOfAccess": {"type": "keyword"},
            "creativeWorkStatus": {"type": "keyword"},
            "creditText": {"type": "text"},
            "date": {"type": "date"},
            "dateCollected": {"type": "date"},
            "dateCreated": {"type": "date"},
            "dateModified": {"type": "date"},
            "dateProcessed": {"type": "date"},
            "datePublished": {"type": "date"},
            "description": {
                "type": "text",
                "analyzer": "nde_analyzer",
                "copy_to": ["all"],
                "fields": {"raw": {"type": "text"}},
            },
            "developmentalStage": {
                "properties": {
                    "@type": {"type": "keyword"},
                    "maxValue": {"type": "double"},
                    "minValue": {"type": "double"},
                    "name": {"type": "text"},
                    "unitCode": {"type": "keyword"},
                    "unitText": {"type": "text"},
                    "value": {"type": "double"},
                }
            },
            "distribution": {
                "properties": {
                    "@id": {"type": "keyword"},
                    "@type": {"type": "keyword"},
                    "contentSize": {"type": "text"},
                    "contentUrl": {"type": "text"},
                    "dateCreated": {"type": "date"},
                    "dateModified": {"type": "date"},
                    "datePublished": {"type": "date"},
                    "description": {"type": "text", "analyzer": "nde_analyzer"},
                    "identifier": {"type": "keyword"},
                    "encodingFormat": {
                        "type": "text",
                        "fields": {"keyword": {"type": "keyword", "ignore_above": 256}},
                    },
                    "name": {"type": "keyword"},
                }
            },
            "doi": {"type": "text", "copy_to": ["all"], "fields": {"keyword": {"type": "keyword"}}},
            "environmentalSystem": {
                "properties": {
                    "@type": {"type": "keyword"},
                    "identifier": {"type": "text", "copy_to": ["all"]},
                    "name": {"type": "text", "copy_to": ["all"]},
                }
            },
            "experimentalPurpose": {"type": "text"},
            "funding": {
                "properties": {
                    "@type": {"type": "keyword"},
                    "identifier": {"type": "text", "analyzer": "nde_analyzer", "copy_to": ["all"]},
                    "url": {"type": "text", "copy_to": ["all"]},
                    "name": {"type": "keyword", "normalizer": "keyword_lowercase_normalizer", "copy_to": ["all"]},
                    "endDate": {"type": "date"},
                    "startDate": {"type": "date"},
                    "projectNumSplit": {
                        "properties": {
                            "applTypeCode": {"type": "text", "copy_to": ["all"]},
                            "activityCode": {"type": "text", "copy_to": ["all"]},
                            "icCode": {"type": "text", "copy_to": ["all"]},
                            "serialNum": {"type": "text", "copy_to": ["all"]},
                            "supportYear": {"type": "text", "copy_to": ["all"]},
                            "fullSupportYear": {"type": "text", "copy_to": ["all"]},
                            "suffixCode": {"type": "text", "copy_to": ["all"]},
                        }
                    },
                    "isBasedOn": {
                        "properties": {
                            "identifier": {"type": "text", "copy_to": ["all"]},
                        }
                    },
                    "funder": {
                        "properties": {
                            "@type": {"type": "keyword"},
                            "alternateName": {"type": "keyword", "copy_to": ["all"]},
                            "class": {"type": "keyword"},
                            "description": {"type": "text", "copy_to": ["all"]},
                            "identifier": {"type": "text", "copy_to": ["all"]},
                            "name": {
                                "type": "keyword",
                                "normalizer": "keyword_lowercase_normalizer",
                                "copy_to": ["all"],
                                "fields": {"raw": {"type": "keyword"}},
                            },
                            "parentOrganization": {"type": "keyword", "copy_to": ["all"]},
                            "role": {"type": "keyword"},
                            "url": {"type": "text", "copy_to": ["all"]},
                            "employee": {
                                "properties": {
                                    "givenName": {"type": "text", "copy_to": ["all"]},
                                    "familyName": {"type": "text", "copy_to": ["all"]},
                                    "name": {
                                        "type": "keyword",
                                        "normalizer": "keyword_lowercase_normalizer",
                                        "copy_to": ["all"],
                                    },
                                }
                            },
                        },
                    },
                }
            },
            "hasPart": {
                "properties": {
                    "@id": {
                        "type": "text",
                        "fields": {"keyword": {"type": "keyword", "ignore_above": 256}},
                    },
                    "@type": {
                        "type": "text",
                        "fields": {"keyword": {"type": "keyword", "ignore_above": 256}},
                    },
                    "additionalType": {
                        "properties": {
                            "name": {"type": "keyword", "copy_to": ["all"]},
                            "url": {"type": "text"},
                        }
                    },
                    "author": {
                        "properties": {
                            "@type": {"type": "text"},
                            "familyName": {"type": "text", "copy_to": ["all"]},
                            "givenName": {"type": "text", "copy_to": ["all"]},
                            "name": {"type": "text", "copy_to": ["all"]},
                        }
                    },
                    "datePublished": {"type": "date"},
                    "encodingFormat": {"type": "text"},
                    "fromPMID": {"type": "boolean"},
                    "identifier": {"type": "keyword", "copy_to": ["all"]},
                    "journalName": {"type": "keyword", "copy_to": ["all"]},
                    "name": {"type": "text", "copy_to": ["all"]},
                    "pmid": {"type": "text", "copy_to": ["all"]},
                    "sameAs": {"type": "keyword", "copy_to": ["all"]},
                    "url": {"type": "text"},
                }
            },
            "healthCondition": {
                "properties": {
                    "@type": {"type": "keyword"},
                    "identifier": {"type": "text", "copy_to": ["all"]},
                    "inDefinedTermSet": {"type": "text", "copy_to": ["all"]},
                    "name": {
                        "type": "keyword",
                        "normalizer": "keyword_lowercase_normalizer",
                        "copy_to": ["all"],
                        "fields": {"raw": {"type": "keyword"}},
                    },
                    "url": {"type": "text", "copy_to": ["all"]},
                    "alternateName": {
                        "type": "keyword",
                        "normalizer": "keyword_lowercase_normalizer",
                        "copy_to": ["all"],
                    },
                    "originalName": {
                        "type": "keyword",
                        "normalizer": "keyword_lowercase_normalizer",
                        "copy_to": ["all"],
                    },
                    "isCurated": {"type": "boolean"},
                    "fromEXTRACT": {"type": "boolean"},
                    "fromPMID": {"type": "boolean"},
                    "curatedBy": {
                        "properties": {
                            "name": {"type": "keyword", "copy_to": ["all"]},
                            "url": {"type": "text", "copy_to": ["all"]},
                            "dateModified": {"type": "date"},
                        }
                    },
                    "sameAs": {
                        "properties": {
                            "identifier": {"type": "text", "copy_to": ["all"]},
                            "name": {
                                "type": "keyword",
                                "normalizer": "keyword_lowercase_normalizer",
                                "copy_to": ["all"],
                            },
                            "url": {"type": "text", "copy_to": ["all"]},
                        }
                    },
                }
            },
            "identifier": {"type": "text", "copy_to": ["all"]},
            "includedInDataCatalog": {
                "properties": {
                    "@type": {"type": "text"},
                    "archivedAt": {"type": "text", "copy_to": ["all"]},
                    "identifier": {"type": "keyword", "copy_to": ["all"]},
                    "name": {"type": "keyword", "copy_to": ["all"]},
                    "url": {"type": "text"},
                    "versionDate": {"type": "date"},
                }
            },
            "infectiousAgent": {
                "properties": {
                    "@type": {"type": "keyword"},
                    "identifier": {"type": "keyword", "copy_to": ["all"]},
                    "inDefinedTermSet": {"type": "text", "copy_to": ["all"]},
                    "name": {"type": "keyword", "normalizer": "keyword_lowercase_normalizer", "copy_to": ["all"]},
                    "url": {"type": "text", "copy_to": ["all"]},
                    "alternateName": {
                        "type": "keyword",
                        "normalizer": "keyword_lowercase_normalizer",
                        "copy_to": ["all"],
                    },
                    "originalName": {
                        "type": "keyword",
                        "normalizer": "keyword_lowercase_normalizer",
                        "copy_to": ["all"],
                    },
                    "commonName": {"type": "keyword", "normalizer": "keyword_lowercase_normalizer", "copy_to": ["all"]},
                    "displayName": {
                        "type": "keyword",
                        "normalizer": "keyword_lowercase_normalizer",
                        "copy_to": ["all"],
                        "fields": {"raw": {"type": "keyword"}},
                    },
                    "isCurated": {"type": "boolean"},
                    "fromEXTRACT": {"type": "boolean"},
                    "fromPMID": {"type": "boolean"},
                    "classification": {
                        "type": "keyword",
                        "normalizer": "keyword_lowercase_normalizer",
                        "copy_to": ["all"],
                    },
                    "curatedBy": {
                        "properties": {
                            "name": {"type": "keyword", "copy_to": ["all"]},
                            "url": {"type": "text", "copy_to": ["all"]},
                            "dateModified": {"type": "date"},
                        }
                    },
                }
            },
            "instrument": {
                "properties": {
                    "name": {"type": "keyword", "copy_to": ["all"]},
                    "url": {"type": "text", "copy_to": ["all"]},
                }
            },
            "isAccessibleForFree": {"type": "boolean"},
            "isBasedOn": {
                "properties": {
                    "@type": {"type": "keyword"},
                    "abstract": {"type": "text"},
                    "actionProcess": {
                        "properties": {
                            "@type": {"type": "keyword"},
                            "step": {"type": "text"},
                        }
                    },
                    "additionalType": {
                        "properties": {
                            "name": {"type": "keyword", "copy_to": ["all"]},
                            "url": {"type": "text"},
                        }
                    },
                    "author": {
                        "properties": {
                            "@type": {"type": "text"},
                            "familyName": {"type": "text", "copy_to": ["all"]},
                            "givenName": {"type": "text", "copy_to": ["all"]},
                            "name": {"type": "text", "copy_to": ["all"]},
                        }
                    },
                    "citation": {"type": "text"},
                    "datePublished": {"type": "date"},
                    "description": {"type": "text", "analyzer": "nde_analyzer"},
                    "disambiguatingDescription": {
                        "type": "text",
                        "analyzer": "nde_analyzer",
                        "copy_to": ["all"],
                    },
                    "doi": {"type": "text", "copy_to": ["all"]},
                    "fromPMID": {"type": "boolean"},
                    "identifier": {"type": "text", "copy_to": ["all"]},
                    "journalName": {"type": "keyword", "copy_to": ["all"]},
                    "name": {"type": "text", "analyzer": "nde_analyzer"},
                    "pmid": {"type": "text", "copy_to": ["all"]},
                    "url": {"type": "text"},
                }
            },
            "isBasisFor": {
                "properties": {
                    "@type": {"type": "keyword"},
                    "author": {
                        "properties": {
                            "@type": {"type": "text"},
                            "familyName": {"type": "text", "copy_to": ["all"]},
                            "givenName": {"type": "text", "copy_to": ["all"]},
                            "name": {"type": "text", "copy_to": ["all"]},
                        }
                    },
                    "datePublished": {"type": "date"},
                    "fromPMID": {"type": "boolean"},
                    "identifier": {"type": "text", "copy_to": ["all"]},
                    "journalName": {"type": "keyword", "copy_to": ["all"]},
                    "name": {"type": "text", "copy_to": ["all"]},
                    "pmid": {"type": "text", "copy_to": ["all"]},
                    "url": {"type": "text"},
                }
            },
            "isControl": {"type": "boolean"},
            "isPartOf": {
                "properties": {
                    "@id": {
                        "type": "text",
                        "fields": {"keyword": {"type": "keyword", "ignore_above": 256}},
                    },
                    "@type": {
                        "type": "text",
                        "fields": {"keyword": {"type": "keyword", "ignore_above": 256}},
                    },
                    "alternateName": {"type": "text", "copy_to": ["all"]},
                    "author": {
                        "properties": {
                            "@type": {"type": "text"},
                            "familyName": {"type": "text", "copy_to": ["all"]},
                            "givenName": {"type": "text", "copy_to": ["all"]},
                            "name": {"type": "text", "copy_to": ["all"]},
                        }
                    },
                    "datePublished": {"type": "date"},
                    "fromPMID": {"type": "boolean"},
                    "identifier": {"type": "keyword", "copy_to": ["all"], "normalizer": "keyword_lowercase_normalizer"},
                    "journalName": {"type": "keyword", "copy_to": ["all"]},
                    "name": {"type": "text", "copy_to": ["all"]},
                    "pmid": {"type": "text", "copy_to": ["all"]},
                    "url": {"type": "text"},
                }
            },
            "isRelatedTo": {
                "properties": {
                    "@type": {
                        "type": "text",
                        "fields": {"keyword": {"type": "keyword", "ignore_above": 256}},
                    },
                    "citation": {
                        "properties": {
                            "pmid": {"type": "text", "copy_to": ["all"]},
                            "url": {"type": "text"},
                        }
                    },
                    "name": {"type": "text", "analyzer": "nde_analyzer", "copy_to": ["all"]},
                    "identifier": {"type": "keyword", "copy_to": ["all"], "normalizer": "keyword_lowercase_normalizer"},
                    "includedInDataCatalog": {
                        "properties": {
                            "@type": {"type": "text"},
                            "name": {"type": "keyword", "copy_to": ["all"]},
                            "url": {"type": "text"},
                            "versionDate": {"type": "date"},
                        }
                    },
                    "hasPart": {
                        "properties": {
                            "@type": {"type": "text"},
                            "identifier": {
                                "type": "keyword",
                                "copy_to": ["all"],
                                "normalizer": "keyword_lowercase_normalizer",
                            },
                        }
                    },
                    "relationship": {"type": "text", "copy_to": ["all"]},
                    "url": {"type": "text"},
                }
            },
            "itemLocation": {
                "properties": {
                    "@type": {"type": "text"},
                    "administrativeType": {"type": "text"},
                    "name": {"type": "text", "copy_to": ["all"]},
                    "geo": {
                        "properties": {
                            "@type": {
                                "type": "text",
                                "fields": {"keyword": {"type": "keyword", "ignore_above": 256}},
                            },
                            "latitude": {"type": "float"},
                            "longitude": {"type": "float"},
                        }
                    },
                }
            },
            "keywords": {"type": "keyword", "normalizer": "keyword_lowercase_normalizer", "copy_to": ["all"]},
            "license": {"type": "text"},
            "locationOfOrigin": {
                "properties": {
                    "@type": {"type": "text"},
                    "administrativeType": {"type": "keyword"},
                    "name": {"type": "text", "copy_to": ["all"]},
                    "identifier": {"type": "keyword", "copy_to": ["all"]},
                    "geo": {
                        "properties": {
                            "@type": {
                                "type": "text",
                                "fields": {"keyword": {"type": "keyword", "ignore_above": 256}},
                            },
                            "altitude": {"type": "text"},
                            "depth": {"type": "text"},
                            "elevation": {"type": "text"},
                            "latitude": {"type": "float"},
                            "longitude": {"type": "float"},
                        }
                    },
                }
            },
            "maintainer": {
                "properties": {
                    "@type": {"type": "text"},
                    "familyName": {"type": "text", "copy_to": ["all"]},
                    "givenName": {"type": "text", "copy_to": ["all"]},
                    "name": {"type": "text", "copy_to": ["all"]},
                }
            },
            "measurementTechnique": {
                "properties": {
                    "@type": {"type": "text"},
                    "description": {"type": "text"},
                    "identifier": {"type": "text", "copy_to": ["all"]},
                    "inDefinedTermSet": {"type": "text", "copy_to": ["all"]},
                    "name": {
                        "type": "keyword",
                        "normalizer": "keyword_lowercase_normalizer",
                        "copy_to": ["all"],
                        "fields": {"raw": {"type": "keyword"}},
                    },
                    "url": {"type": "text", "copy_to": ["all"]},
                }
            },
            "name": {
                "type": "text",
                "analyzer": "nde_analyzer",
                "copy_to": ["all"],
                "fields": {
                    "phrase_suggester": {"type": "text", "analyzer": "phrase_suggester"},
                    "raw": {"type": "keyword"},
                },
            },
            "project": {"type": "text", "copy_to": ["all"]},
            "sameAs": {
                "type": "text",
                "fields": {"keyword": {"type": "keyword", "ignore_above": 256}},
            },
            "sampleAvailability": {"type": "boolean"},
            "sampleProcess": {"type": "text", "copy_to": ["all"]},
            "sampleQuantity": {
                "properties": {
                    "@type": {"type": "keyword"},
                    "maxValue": {"type": "double"},
                    "minValue": {"type": "double"},
                    "name": {"type": "text"},
                    "unitText": {"type": "text"},
                    "value": {"type": "double"},
                }
            },
            "sampleState": {"type": "text"},
            "sampleStorageTemperature": {
                "properties": {
                    "@type": {"type": "text"},
                    "maxValue": {"type": "double"},
                    "minValue": {"type": "double"},
                    "name": {"type": "text"},
                    "unitText": {"type": "text"},
                    "value": {"type": "integer"},
                }
            },
            "sampleType": {
                "properties": {
                    "@type": {"type": "keyword"},
                    "name": {"type": "keyword", "copy_to": ["all"]},
                    "url": {"type": "text", "copy_to": ["all"]},
                }
            },
            "sdPublisher": {
                "properties": {
                    "@type": {"type": "keyword", "copy_to": ["all"]},
                    "identifier": {"type": "keyword", "copy_to": ["all"]},
                    "name": {"type": "keyword", "copy_to": ["all"]},
                    "url": {"type": "keyword"},
                }
            },
            "sex": {"type": "keyword", "copy_to": ["all"]},
            # Sample locations moved here from locationOfOrigin / itemLocation (schema
            # 2026-11-18); locationType tells collection places from item locations.
            "spatialCoverage": {
                "properties": {
                    "@type": {
                        "type": "text",
                        "fields": {"keyword": {"type": "keyword", "ignore_above": 256}},
                    },
                    "administrativeType": {"type": "keyword"},
                    "locationType": {"type": "keyword"},
                    "geo": {
                        "properties": {
                            "@type": {
                                "type": "text",
                                "fields": {"keyword": {"type": "keyword", "ignore_above": 256}},
                            },
                            "depth": {"type": "text"},
                            "elevation": {"type": "text"},
                            "latitude": {"type": "float"},
                            "longitude": {"type": "float"},
                        }
                    },
                    # copy_to: free-text search finds records by place name, as it did
                    # for Sample locationOfOrigin / itemLocation names.
                    "name": {
                        "type": "text",
                        "fields": {"keyword": {"type": "keyword", "ignore_above": 256}},
                        "copy_to": ["all"],
                    },
                    "identifier": {
                        "type": "text",
                        "fields": {"keyword": {"type": "keyword", "ignore_above": 256}},
                    },
                }
            },
            "species": {
                "properties": {
                    "@type": {"type": "keyword"},
                    "additionalType": {
                        "properties": {
                            "name": {"type": "keyword", "copy_to": ["all"]},
                            "url": {"type": "text"},
                        }
                    },
                    "alternateName": {
                        "type": "keyword",
                        "normalizer": "keyword_lowercase_normalizer",
                        "copy_to": ["all"],
                    },
                    "classification": {
                        "type": "keyword",
                        "normalizer": "keyword_lowercase_normalizer",
                        "copy_to": ["all"],
                    },
                    "commonName": {
                        "type": "keyword",
                        "normalizer": "keyword_lowercase_normalizer",
                        "copy_to": ["all"],
                    },
                    "curatedBy": {
                        "properties": {
                            "name": {"type": "keyword", "copy_to": ["all"]},
                            "url": {"type": "text", "copy_to": ["all"]},
                            "dateModified": {"type": "date"},
                        }
                    },
                    "displayName": {
                        "type": "keyword",
                        "normalizer": "keyword_lowercase_normalizer",
                        "copy_to": ["all"],
                        "fields": {"raw": {"type": "keyword"}},
                    },
                    "fromEXTRACT": {"type": "boolean"},
                    "fromPMID": {"type": "boolean"},
                    "identifier": {"type": "keyword", "copy_to": ["all"]},
                    "inDefinedTermSet": {"type": "text", "copy_to": ["all"]},
                    "isCurated": {"type": "boolean"},
                    "name": {
                        "type": "keyword",
                        "normalizer": "keyword_lowercase_normalizer",
                        "copy_to": ["all"],
                    },
                    "originalName": {
                        "type": "keyword",
                        "normalizer": "keyword_lowercase_normalizer",
                        "copy_to": ["all"],
                    },
                    "url": {"type": "text", "copy_to": ["all"]},
                }
            },
            "studyTitle": {"type": "text"},
            "studyID": {
                "properties": {
                    "identifier": {"type": "keyword", "copy_to": ["all"]},
                    "url": {"type": "text", "copy_to": ["all"]},
                }
            },
            "temporalCoverage": {
                "properties": {
                    "@type": {"type": "text"},
                    "duration": {"type": "text", "copy_to": ["all"]},
                    "endDate": {"type": "date"},
                    "name": {"type": "text"},
                    "startDate": {"type": "date"},
                    "temporalType": {"type": "text"},
                }
            },
            "url": {"type": "text", "copy_to": ["all"]},
            "variableMeasured": {
                "properties": {
                    "@type": {"type": "keyword"},
                    "alternateName": {
                        "type": "keyword",
                        "normalizer": "keyword_lowercase_normalizer",
                        "copy_to": ["all"],
                    },
                    "curatedBy": {
                        "properties": {
                            "name": {"type": "keyword", "copy_to": ["all"]},
                            "url": {"type": "text", "copy_to": ["all"]},
                            "dateModified": {"type": "date"},
                        }
                    },
                    "description": {"type": "text"},
                    "fromEXTRACT": {"type": "boolean"},
                    "fromPMID": {"type": "boolean"},
                    "identifier": {"type": "text", "copy_to": ["all"]},
                    "inDefinedTermSet": {"type": "text", "copy_to": ["all"]},
                    "isCurated": {"type": "boolean"},
                    "name": {
                        "type": "keyword",
                        "normalizer": "keyword_lowercase_normalizer",
                        "copy_to": ["all"],
                        "fields": {"raw": {"type": "keyword"}},
                    },
                    "originalName": {
                        "type": "keyword",
                        "normalizer": "keyword_lowercase_normalizer",
                        "copy_to": ["all"],
                    },
                    "url": {"type": "text", "copy_to": ["all"]},
                }
            },
            "usageInfo": {
                "properties": {
                    "@type": {"type": "keyword"},
                    "description": {"type": "text", "analyzer": "nde_analyzer", "copy_to": ["all"]},
                    "name": {"type": "text", "analyzer": "nde_analyzer", "copy_to": ["all"]},
                    "url": {"type": "text", "copy_to": ["all"]},
                }
            },
        }

        return mapping


class NDECombinedUploader(NDESourceUploader):
    """
    Combines mappings from both NDESourceUploader and NDESourceSampleUploader
    """

    @classmethod
    def get_mapping(cls):
        mapping1 = NDESourceUploader.get_mapping()
        mapping2 = NDESourceSampleUploader.get_mapping()
        combined_mapping = merge_struct(mapping1, mapping2)
        return combined_mapping
