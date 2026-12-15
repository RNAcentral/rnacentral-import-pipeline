# -*- coding: utf-8 -*-

"""
Copyright [2009-2026] EMBL-European Bioinformatics Institute
Licensed under the Apache License, Version 2.0 (the "License");
you may not use this file except in compliance with the License.
You may obtain a copy of the License at
http://www.apache.org/licenses/LICENSE-2.0
Unless required by applicable law or agreed to in writing, software
distributed under the License is distributed on an "AS IS" BASIS,
WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
See the License for the specific language governing permissions and
limitations under the License.
"""

from rnacentral_pipeline.rnacentral.precompute.qa import repetitive_regions

from .. import builders as b


def test_ok_when_repeatmasker_has_no_result():
    result = repetitive_regions.validate(b.sequence(from_repeat=None))

    assert result.has_issue is False
    assert result.message is None


def test_ok_when_sequence_has_no_repeats():
    result = repetitive_regions.validate(b.sequence(from_repeat=False))

    assert result.has_issue is False
    assert result.message is None


def test_not_ok_when_sequence_overlaps_repeat():
    result = repetitive_regions.validate(b.sequence(from_repeat=True))

    assert result.has_issue is True
    assert (
        result.message
        == "At least half of this sequence is repetitive, as annotated by RepeatMasker"
    )
