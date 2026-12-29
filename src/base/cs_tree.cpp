/*============================================================================
 * Tree structure used to store data and settings.
 *============================================================================*/

/*
  This file is part of code_saturne, a general-purpose CFD tool.

  Copyright (C) 1998-2026 EDF S.A.

  This program is free software; you can redistribute it and/or modify it under
  the terms of the GNU General Public License as published by the Free Software
  Foundation; either version 2 of the License, or (at your option) any later
  version.

  This program is distributed in the hope that it will be useful, but WITHOUT
  ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
  FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more
  details.

  You should have received a copy of the GNU General Public License along with
  this program; if not, write to the Free Software Foundation, Inc., 51 Franklin
  Street, Fifth Floor, Boston, MA 02110-1301, USA.
*/

/*----------------------------------------------------------------------------*/

#include "base/cs_defs.h"

/*----------------------------------------------------------------------------
 * Standard C library headers
 *----------------------------------------------------------------------------*/

#include <assert.h>
#include <ctype.h>
#include <errno.h>
#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/*----------------------------------------------------------------------------
 * Local headers
 *----------------------------------------------------------------------------*/

#include "base/cs_mem.h"
#include "base/cs_notebook.h"

/*----------------------------------------------------------------------------
 * Header for the current file
 *----------------------------------------------------------------------------*/

#include "base/cs_tree.h"

/*=============================================================================
 * Additional doxygen documentation
 *============================================================================*/

/*!
  \file cs_tree.cpp
        Tree structure used to store data and settings.
*/

/*! \cond DOXYGEN_SHOULD_SKIP_THIS */

/*============================================================================
 * Macro definitions
 *============================================================================*/

/*============================================================================
 * Type and structure definitions
 *============================================================================*/

/*============================================================================
 * Static global variables
 *============================================================================*/

static const int _any_type
  = (  CS_TREE_NODE_CHAR | CS_TREE_NODE_INT
     | CS_TREE_NODE_REAL | CS_TREE_NODE_BOOL);

static const int _no_char_type
  = (CS_TREE_NODE_INT | CS_TREE_NODE_REAL | CS_TREE_NODE_BOOL);

/*============================================================================
 * Private function definitions
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Normalize a string, transforming all line control/tab characters
 *         to single whitespace, and optionally converting it to lowercase.
 *
 * \param[in, out]  s      string to normalize
 * \param[in]       lower  if true, convert string to lowercase
 *
 * \return  normalized string length
 */
/*----------------------------------------------------------------------------*/

static size_t
_normalize_string(char  *s,
                  bool   lower)
{
  size_t l = strlen(s);
  size_t j = 0;

  if (lower) {
    for (size_t i = 0; i < l; i++)
      s[i] = tolower(s[i]);
  }

  for (size_t i = 0; i < l; i++) {
    if (s[i] == '\t' || s[i] == '\n' || s[i] == '\r') {
      if (j > 0) {
        if (s[j] != ' ')
          s[j++] = ' ';
      }
    }
    else
      s[j++] = s[i];
  }

  if (j > 0) {
    if (s[j-1] == ' ')
      j -= 1;
  }

  s[j] = '\0';

  return j;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Convert a string to a real value.
 *
 * The string may define a real number, or the name of a notebook
 * parameter, in which case the parameter's value is returned.
 *
 * A string starting as a number is converted as a number, as names of
 * notebook parameters may not start with a digit.
 *
 * \param[in]  node_name  name of the associated node (for error messages)
 * \param[in]  s          string to convert
 *
 * \return  converted value
 */
/*----------------------------------------------------------------------------*/

static cs_real_t
_string_to_real(const char  *node_name,
                const char  *s)
{
  char *end = nullptr;

  errno = 0;
  cs_real_t v = strtod(s, &end);

  if (end != s) {
    if (errno != 0)
      bft_error(__FILE__, __LINE__, 0,
                _("Error parsing \"%s\" as real for node %s:\n\n"
                  "  %s"), s, node_name, strerror(errno));
    return v;
  }

  if (cs_notebook_parameter_is_present(s, nullptr) == 0)
    bft_error(__FILE__, __LINE__, 0,
              _("Error parsing \"%s\" for node %s:\n\n"
                "  this is neither a real number nor the name of\n"
                "  a notebook parameter."), s, node_name);

  return cs_notebook_parameter_value_by_name(s);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Convert a string to an integer value.
 *
 * The string may define an integer, or the name of a notebook parameter
 * whose value is an integer, in which case the parameter's value is
 * returned.
 *
 * A string starting as a number is converted as a number, as names of
 * notebook parameters may not start with a digit.
 *
 * \param[in]  node_name  name of the associated node (for error messages)
 * \param[in]  s          string to convert
 *
 * \return  converted value
 */
/*----------------------------------------------------------------------------*/

static int
_string_to_int(const char  *node_name,
               const char  *s)
{
  char *end = nullptr;

  errno = 0;
  long v = strtol(s, &end, 10);

  if (end != s) {
    if (errno != 0)
      bft_error(__FILE__, __LINE__, 0,
                _("Error parsing \"%s\" as integer for node %s:\n\n"
                  "  %s"), s, node_name, strerror(errno));
    return v;
  }

  if (cs_notebook_parameter_is_present(s, nullptr) == 0)
    bft_error(__FILE__, __LINE__, 0,
              _("Error parsing \"%s\" for node %s:\n\n"
                "  this is neither an integer nor the name of\n"
                "  a notebook parameter."), s, node_name);

  cs_real_t x = cs_notebook_parameter_value_by_name(s);

  if (x != floor(x) || x < INT_MIN || x > INT_MAX)
    bft_error(__FILE__, __LINE__, 0,
              _("Error parsing \"%s\" for node %s:\n\n"
                "  the value of notebook parameter %s (%g)\n"
                "  is not an integer."), s, node_name, s, x);

  return (int)x;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Search for a node located at path from node
 *
 * If the node does not exist, it is created.
 *
 * \param[in] node  pointer to the node where we start searching
 * \param[in] path  string describing the path access
 *
 * \return a pointer to the node
 */
/*----------------------------------------------------------------------------*/

static cs_tree_node_t *
_find_or_create_node(cs_tree_node_t   *node,
                     const char       *path)
{
  cs_tree_node_t  *_nodes = node;
  cs_tree_node_t  *_node = nullptr;

  const size_t  path_len = strlen(path);
  char  _name[128];
  char *name = nullptr;
  size_t  start = 0, level_len = 0;

  while (start < path_len) {

    const char *p = path + start;
    level_len = strcspn(p, "/");
    if (level_len == 0) { /* path begins with / or // appears */
      start += 1;
      continue;
    }
    if (level_len + 1 == path_len)
      level_len += 1;

    if (level_len > 128) {
      CS_MALLOC(name, level_len, char);
      strncpy(name, p, level_len);
    }
    else {
      strncpy(_name, p, level_len);
      _name[level_len] ='\0';
      name = _name;
    }

    /* Search for the node with the given name */
    if (_nodes->children == nullptr)
      _nodes = _nodes->add_child(name);
    else
      _nodes = _nodes->children;

    for (_node = _nodes; _node != nullptr; _node = _node->next)
      if (strcmp(_node->name, name) == 0)
        break;

    if (_node == nullptr)
      _nodes = _nodes->add_sibling(name);
    else
      _nodes = _node;

    if (name != _name)
      CS_FREE(name);

    start += level_len + 1;

  } /* Manipulate the path */

  return _node;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Search for a node located at path from node
 *
 * If the node does not exist, nullptr is returned.
 *
 * \param[in] parent  pointer to the node where we start searching
 * \param[in] path    string describing the path access
 *
 * \return a pointer to the node, or nullptr
 */
/*----------------------------------------------------------------------------*/

static cs_tree_node_t *
_find_node(cs_tree_node_t   *parent,
           const char       *path)
{
  cs_tree_node_t  *_nodes = (cs_tree_node_t *)parent;
  cs_tree_node_t  *_node = nullptr;

  const char *p = path;

  while (p[0] != '\0') {

    if (p[0] == '/') { /* path begins with "/" */
      p++;
      continue;
    }

    _nodes = _nodes->children;
    if (_nodes == nullptr)
      return _nodes;

    size_t level_len = 0;
    while (p[level_len] != '/' && p[level_len] != '\0')
      level_len++;

    /* Search for the node with the given name */

    for (_node = _nodes; _node != nullptr; _node = _node->next)
      if (strncmp(_node->name, p, level_len) == 0) {
        if (strlen(_node->name) == level_len)
          break;
      }

    _nodes = _node;

    if (_nodes == nullptr)
      return nullptr;

    p += level_len;

  } /* Manipulate the path */

  return _node;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Retrieve the pointer to a node matching a given sub-path.
 *
 * This node is located at "path" from the given node or one of its
 * descendants, with the path separator indicated by a "/".
 *
 * In case of multiple nodes sharing the given path, the first such node
 * is returned, using a depth-first search.
 *
 * \param[in]  root      pointer to the root node where we start searching
 * \param[in]  sub_path  string describing the path access
 *
 * \return  pointer to the first matching node, or null if not found
 */
/*----------------------------------------------------------------------------*/

static cs_tree_node_t *
_find_sub_node(cs_tree_node_t  *root,
               const char      *sub_path)
{
  cs_tree_node_t *retval = nullptr;
  cs_tree_node_t *tn = root->children;

  /* Check root first */
  retval = cs_tree_get_node(root, sub_path);

  /* Recursively search descendants */
  while (retval == nullptr && tn != nullptr) {
    retval = _find_sub_node(tn, sub_path);
    tn = tn->next;
  }

  return retval;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Retrieve the pointer to a node with a given name.
 *
 * In case of multiple nodes sharing the given name, the first such node
 * is returned, using a depth-first search.
 *
 * \param[in]  root  pointer to the root node where we start searching
 * \param[in]  name  node name searched for
 *
 * \return  pointer to the first matching node, or null if not found
 */
/*----------------------------------------------------------------------------*/

static cs_tree_node_t *
_find_sub_node_simple(cs_tree_node_t  *root,
                      const char      *name)
{
  cs_tree_node_t *retval = nullptr;
  cs_tree_node_t *tn = root->children;

  /* Check root first */
  retval = root->get_child(name);

  /* Recursively search descendants */
  while (retval == nullptr && tn != nullptr) {
    retval = _find_sub_node_simple(tn, name);
    tn = tn->next;
  }

  return retval;
}

/*! (DOXYGEN_SHOULD_SKIP_THIS) \endcond */

/*============================================================================
 * Public function prototypes
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Custom operator new for cs::tree::node.
 *
 * \param[in]  size         size to allocate
 * \param[in]  file_name    caller file
 * \param[in]  line_number  caller line
 *
 * \return pointer to allocated memory
 */
/*----------------------------------------------------------------------------*/

void *
cs::tree::node::operator new
(
  std::size_t  size,
  const char  *file_name,
  const int    line_number
)
{
  return cs_mem_malloc(1, size, "cs::tree::node::new",
                       file_name, line_number);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Custom operator delete for cs::tree::node.
 *
 * \param[in]  ptr  pointer to free
 */
/*----------------------------------------------------------------------------*/

void
cs::tree::node::operator delete(void *ptr)
{
  cs_mem_free(ptr, "cs::tree::node::delete",
              CS_CALLER_FILE(), CS_CALLER_LINE());
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Custom operator delete with location for cs::tree::node.
 *
 * \param[in]  ptr          pointer to free
 * \param[in]  file_name    caller file
 * \param[in]  line_number  caller line
 */
/*----------------------------------------------------------------------------*/

void
cs::tree::node::operator delete
(
  void        *ptr,
  const char  *file_name,
  const int    line_number
)
{
  cs_mem_free(ptr, "cs::tree::node::delete",
              file_name, line_number);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Construct a node.
 *
 * \param[in]  node_name  name of the node, or nullptr
 */
/*----------------------------------------------------------------------------*/

cs::tree::node::node(const char  *node_name)
{
  if (node_name != nullptr) {
    size_t len = strlen(node_name);
    CS_MALLOC(this->name, len + 1, char);
    strcpy(this->name, node_name);
  }
  else
    this->name = nullptr;

  this->desc = nullptr;
  this->flag = 0;
  this->value = nullptr;
  this->size = 0;

  this->parent = this->children = nullptr;
  this->prev = this->next = nullptr;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Destroy a node and all its descendants.
 */
/*----------------------------------------------------------------------------*/

cs::tree::node::~node()
{
  node *c = this->children;
  while (c != nullptr) {
    node *next_c = c->next;
    c->parent = nullptr;
    c->prev = nullptr;
    c->next = nullptr;
    delete c;
    c = next_c;
  }
  this->children = nullptr;

  if (this->prev != nullptr)
    this->prev->next = this->next;
  if (this->next != nullptr)
    this->next->prev = this->prev;
  if (this->parent != nullptr && this->parent->children == this)
    this->parent->children = this->next;

  if (this->name != nullptr)
    CS_FREE(this->name);
  if (this->desc != nullptr)
    CS_FREE(this->desc);
  if (this->value != nullptr)
    CS_FREE(this->value);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Name or rename this node.
 *
 * \param[in]  new_name  name to set
 */
/*----------------------------------------------------------------------------*/

void
cs::tree::node::set_name
(
  const char *new_name
)
{
  CS_REALLOC(this->name, strlen(new_name) + 1, char);
  strcpy(this->name, new_name);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Return a child node with a given name.
 *
 * \param[in]  child_name  name of child node
 *
 * \return pointer to child node if found, or nullptr
 */
/*----------------------------------------------------------------------------*/

cs::tree::node *
cs::tree::node::get_child
(
  const char *child_name
)
{
  for (node *c = this->children; c != nullptr; c = c->next) {
    if (strcmp(c->name, child_name) == 0)
      return c;
  }
  return nullptr;
}

const cs::tree::node *
cs::tree::node::get_child
(
  const char *child_name
) const
{
  for (node *c = this->children; c != nullptr; c = c->next) {
    if (strcmp(c->name, child_name) == 0)
      return c;
  }
  return nullptr;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Return the next sibling node with the same name as this node.
 *
 * \return pointer to next sibling node with same name, or nullptr
 */
/*----------------------------------------------------------------------------*/

cs::tree::node *
cs::tree::node::get_next_of_name()
{
  for (node *c = this->next; c != nullptr; c = c->next) {
    if (strcmp(c->name, this->name) == 0)
      return c;
  }
  return nullptr;
}

const cs::tree::node *
cs::tree::node::get_next_of_name() const
{
  for (node *c = this->next; c != nullptr; c = c->next) {
    if (strcmp(c->name, this->name) == 0)
      return c;
  }
  return nullptr;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Search for a child node with a given name and return its tag value.
 *
 * \param[in]  tag  name of child node used as tag
 *
 * \return string value associated to tag if found, or nullptr
 */
/*----------------------------------------------------------------------------*/

const char *
cs::tree::node::get_tag
(
  const char *tag
)
{
  const char *retval = nullptr;

  node *child = this->children;
  while (child != nullptr) {
    if (strcmp(child->name, tag) != 0)
      child = child->next;
    else
      break;
  }

  if (child != nullptr) {
    if (child->flag & CS_TREE_NODE_CHAR)
      retval = (const char *)(child->value);

    else if (child->flag & _no_char_type)
      bft_error(__FILE__, __LINE__, 0,
                "Tree node %s accessed as type %d (string),\n"
                "but previously accessed as type %d.",
                child->name, CS_TREE_NODE_CHAR, (child->flag & _no_char_type));

    else {
      retval = (const char *)(child->value);
      child->flag =   ((child->flag | _any_type) - _any_type)
                    | CS_TREE_NODE_CHAR;
    }
    if (! (child->flag & CS_TREE_NODE_TAG))
      child->flag = child->flag | CS_TREE_NODE_TAG;
  }

  return retval;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Assign a tag to this node.
 *
 * \param[in]  tag      name of child node used as tag
 * \param[in]  tag_str  character string to be copied to tag
 */
/*----------------------------------------------------------------------------*/

void
cs::tree::node::set_tag
(
  const char *tag,
  const char *tag_str
)
{
  node *child = this->get_child(tag);
  if (child == nullptr)
    child = this->add_child(tag);

  child->set_value_str(tag_str);
  child->flag |= CS_TREE_NODE_TAG;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Return a character string value associated to a node if present.
 *
 * If the node was never accessed before and the value type was not defined,
 * it is set to CS_TREE_NODE_CHAR. If it was previously converted to
 * a different type, an error is returned.
 *
 * \param[in]  node  pointer to a cs_tree_node_t to access, or nullptr
 *
 * \return  associated string, or nullptr
 */
/*----------------------------------------------------------------------------*/

const char *
cs::tree::node::get_value_str()
{
  const char *retval = nullptr;

  if (this->flag & CS_TREE_NODE_CHAR)
    retval = (const char *)(this->value);

  else if (this->flag & _no_char_type)
    bft_error(__FILE__, __LINE__, 0,
              "Tree node %s accessed as type %d (string),\n"
              "but previously accessed as type %d.",
              this->name, CS_TREE_NODE_CHAR, (this->flag & _no_char_type));

  else {
    retval = (const char *)(this->value);
    this->flag = ((this->flag | _any_type) - _any_type) | CS_TREE_NODE_CHAR;
  }

  return retval;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Assign a character string value to this node.
 *
 * \param[in]  val  pointer to character string
 */
/*----------------------------------------------------------------------------*/

void
cs::tree::node::set_value_str
(
  const char *val
)
{
  this->flag = ((this->flag | _any_type) - _any_type) | CS_TREE_NODE_CHAR;

  if (val == nullptr) {
    CS_FREE(this->value);
    return;
  }

  this->size = 1;
  CS_REALLOC(this->value, strlen(val) + 1, char);
  strcpy((char *)this->value, val);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Return array of boolean values associated to this node if present.
 *
 * \return pointer to associated values, or nullptr
 */
/*----------------------------------------------------------------------------*/

const bool *
cs::tree::node::get_values_bool()
{
  const bool *retval = nullptr;

  if (this->flag & CS_TREE_NODE_BOOL)
    retval = (const bool *)(this->value);

  else if (this->flag & _no_char_type)
    bft_error(__FILE__, __LINE__, 0,
              "Tree node %s accessed as type %d (boolean),\n"
              "but previously accessed as type %d.",
              this->name, CS_TREE_NODE_BOOL, (this->flag & _no_char_type));

  else if (this->value != nullptr) {
    char *s = static_cast<char *>(this->value);
    size_t l = _normalize_string(s, true);
    bool *v = nullptr;
    if (l > 0) {
      this->size = 1;
      for (size_t i = 0; i < l; i++) {
        if (s[i] == ' ')
          this->size += 1;
      }
      CS_MALLOC(v, this->size, bool);
      int n = 0;
      size_t i = 0;
      while (i < l) {
        size_t j;
        for (j = i; j < l+1; j++) {
          if (s[j] == ' ' || s[j] == '\0') {
            s[j] = '\0';
            break;
          }
        }
        const char *_s = s + i;
        if (   strcmp(_s, "true") == 0
            || strcmp(_s, "yes") == 0
            || strcmp(_s, "on") == 0
            || strcmp(s, "1") == 0)
          v[n] = true;
        else
          v[n] = false;
        n++;
        i = j + 1;
      }
      assert(this->size == n);
    }
    CS_FREE(this->value);
    this->value = v;
    this->flag = ((this->flag | _any_type) - _any_type) | CS_TREE_NODE_BOOL;
    retval = (const bool *)(this->value);
  }

  return retval;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Assign an array of boolean values to this node.
 *
 * \param[in]  n    number of elements in val
 * \param[in]  val  array of boolean
 */
/*----------------------------------------------------------------------------*/

void
cs::tree::node::set_values_bool
(
  int         n,
  const bool *val
)
{
  if (val == nullptr)
    n = 0;

  this->size = n;
  this->flag = ((this->flag | _any_type) - _any_type) | CS_TREE_NODE_BOOL;
  CS_REALLOC(this->value, this->size, bool);

  if (this->size > 0)
    memcpy(this->value, val, this->size*sizeof(bool));
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Return an array of integer values associated to this node if present.
 *
 * \return pointer to associated array, or nullptr
 */
/*----------------------------------------------------------------------------*/

const int *
cs::tree::node::get_values_int()
{
  const int *retval = nullptr;

  if (this->flag & CS_TREE_NODE_INT)
    retval = (const int *)(this->value);

  else if (this->flag & _no_char_type)
    bft_error(__FILE__, __LINE__, 0,
              "Tree node %s accessed as type %d (integer),\n"
              "but previously accessed as type %d.",
              this->name, CS_TREE_NODE_INT, (this->flag & _no_char_type));

  else if (this->value != nullptr) {
    char *s = static_cast<char *>(this->value);
    size_t l = _normalize_string(s, false);
    int *v = nullptr;
    if (l > 0) {
      this->size = 1;
      for (size_t i = 0; i < l; i++) {
        if (s[i] == ' ')
          this->size += 1;
      }
      CS_MALLOC(v, this->size, int);
      int n = 0;
      size_t i = 0;
      while (i < l) {
        size_t j;
        for (j = i; j < l+1; j++) {
          if (s[j] == ' ' || s[j] == '\0') {
            s[j] = '\0';
            break;
          }
        }
        v[n] = _string_to_int(this->name, s+i);
        n++;
        i = j + 1;
      }
      assert(this->size == n);
    }
    CS_FREE(this->value);
    this->value = v;
    this->flag = ((this->flag | _any_type) - _any_type) | CS_TREE_NODE_INT;
    retval = (const int *)(this->value);
  }

  return retval;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Assign an array of integer values to this node.
 *
 * \param[in]  n    number of elements in val
 * \param[in]  val  array of integers
 */
/*----------------------------------------------------------------------------*/

void
cs::tree::node::set_values_int
(
  int        n,
  const int *val
)
{
  if (val == nullptr)
    n = 0;

  this->size = n;
  this->flag = ((this->flag | _any_type) - _any_type) | CS_TREE_NODE_INT;
  CS_REALLOC(this->value, this->size, int);

  if (this->size > 0)
    memcpy(this->value, val, this->size*sizeof(int));
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Return an array of real values associated to this node if present.
 *
 * \return pointer to associated array, or nullptr
 */
/*----------------------------------------------------------------------------*/

const cs_real_t *
cs::tree::node::get_values_real()
{
  const cs_real_t *retval = nullptr;

  if (this->flag & CS_TREE_NODE_REAL)
    retval = (const cs_real_t *)(this->value);

  else if (this->flag & _no_char_type)
    bft_error(__FILE__, __LINE__, 0,
              "Tree node %s accessed as type %d (real),\n"
              "but previously accessed as type %d.",
              this->name, CS_TREE_NODE_REAL, (this->flag & _no_char_type));

  else if (this->value != nullptr) {
    char *s = static_cast<char *>(this->value);
    size_t l = _normalize_string(s, false);
    cs_real_t *v = nullptr;
    if (l > 0) {
      this->size = 1;
      for (size_t i = 0; i < l; i++) {
        if (s[i] == ' ')
          this->size += 1;
      }
      CS_MALLOC(v, this->size, cs_real_t);
      int n = 0;
      size_t i = 0;
      while (i < l) {
        size_t j;
        for (j = i; j < l+1; j++) {
          if (s[j] == ' ' || s[j] == '\0') {
            s[j] = '\0';
            break;
          }
        }
        v[n] = _string_to_real(this->name, s+i);
        n++;
        i = j + 1;
      }
      assert(this->size == n);
    }
    CS_FREE(this->value);
    this->value = v;
    this->flag = ((this->flag | _any_type) - _any_type) | CS_TREE_NODE_REAL;
    retval = (const cs_real_t *)(this->value);
  }

  return retval;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Assign an array of real values to this node.
 *
 * \param[in]  n    number of elements in val
 * \param[in]  val  array of real values
 */
/*----------------------------------------------------------------------------*/

void
cs::tree::node::set_values_real
(
  int              n,
  const cs_real_t *val
)
{
  if (val == nullptr)
    n = 0;

  this->size = n;
  this->flag = ((this->flag | _any_type) - _any_type) | CS_TREE_NODE_REAL;
  CS_REALLOC(this->value, this->size, cs_real_t);

  if (this->size > 0)
    memcpy(this->value, val, this->size*sizeof(cs_real_t));
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Return a string value associated to a child node if present.
 *
 * The behavior is similar to that of \ref cs_tree_node_get_value_str.

 * \param[in]  node        pointer to a cs_tree_node_t to access, or nullptr
 * \param[in]  child_name  name of child node
 *
 * \return  pointer to associated values, or nullptr
 */
/*----------------------------------------------------------------------------*/

const char *
cs::tree::node::get_child_value_str
(
  const char *child_name
)
{
  const char *retval = nullptr;

  node *child = this->get_child(child_name);
  if (child != nullptr)
    retval = child->get_value_str();

  return retval;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Return array of boolean values associated to a child node if present.
 *
 * \param[in]  child_name  name of child node
 *
 * \return pointer to associated values, or nullptr
 */
/*----------------------------------------------------------------------------*/

const bool *
cs::tree::node::get_child_values_bool
(
  const char *child_name
)
{
  const bool *retval = nullptr;

  node *child = this->get_child(child_name);
  if (child != nullptr)
    retval = child->get_values_bool();

  return retval;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Return array of integer values associated to a child node if present.
 *
 * \param[in]  child_name  name of child node
 *
 * \return pointer to associated array, or nullptr
 */
/*----------------------------------------------------------------------------*/

const int *
cs::tree::node::get_child_values_int
(
  const char *child_name
)
{
  const int *retval = nullptr;

  node *child = this->get_child(child_name);
  if (child != nullptr)
    retval = child->get_values_int();

  return retval;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Return an array of real values associated to a child node if present.
 *
 * \param[in]  child_name  name of child node
 *
 * \return pointer to associated array, or nullptr
 */
/*----------------------------------------------------------------------------*/

const cs_real_t *
cs::tree::node::get_child_values_real
(
  const char *child_name
)
{
  const cs_real_t *retval = nullptr;

  node *child = this->get_child(child_name);
  if (child != nullptr)
    retval = child->get_values_real();

  return retval;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Retrieve pointer to a node with child having a given tag value.
 *
 * \param[in]  tag        name of the required "tag" child
 * \param[in]  tag_value  value of the required "tag" child
 *
 * \return pointer to the node, or nullptr if not found
 */
/*----------------------------------------------------------------------------*/

cs::tree::node *
cs::tree::node::get_sibling_with_tag
(
  const char *tag,
  const char *tag_value
)
{
  node *sn = this;
  node *cn = sn;

  do {

    if (strcmp(cn->name, this->name) == 0) {
      const char *s = cn->get_tag(tag);
      if (s != nullptr) {
        if (strcmp(s, tag_value) == 0)
          return cn;
      }
    }

    cn = cn->next;
    if (cn == nullptr) {
      cn = sn;
      while (cn->prev != nullptr)
        cn = cn->prev;
    }

  } while (cn != sn);

  return nullptr;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Dump a node structure.
 *
 * \param[in]  log    indicate which log file to use
 * \param[in]  depth  shift to apply when printing
 * \param[in]  node   pointer to a node to dump
 */
/*----------------------------------------------------------------------------*/

static void
_node_dump(cs_log_t                log,
           int                     depth,
           const cs::tree::node   *node)
{
  const int  n_element_by_line = 9;
  char  _shift[65] = "";
  char  *shift = _shift;
  if (depth > 31)
    CS_MALLOC(shift, (depth+1)*2+1, char);

  for (int i = 0; i < 2*depth; i++)
    shift[i] = ' ';
  shift[2*depth] = '\0';

  cs_log_printf(log, "%snode_pointer: %p\n", shift, (const void *)node);
  if (node == nullptr) {
    if (shift != _shift)
      CS_FREE(shift);
    return;
  }

  strcat(shift, "  ");

  if (node->name == nullptr)
    cs_log_printf(log, "%sname: nullptr\n", shift);
  else
    cs_log_printf(log, "%sname: %s\n", shift, node->name);

  if (node->value != nullptr) {

    switch (node->size) {

    case 0:
      bft_error(__FILE__, __LINE__, 0,
                " Incompatibility: node->value != nullptr and node->size = 0.\n");
      break;

    case 1:
      if (node->flag & CS_TREE_NODE_INT)
        cs_log_printf(log, "%svalue: %d\n", shift, ((int *)node->value)[0]);
      else if (node->flag & CS_TREE_NODE_REAL)
        cs_log_printf(log, "%svalue: %-6.4e\n", shift,
                      ((cs_real_t *)node->value)[0]);
      else if (node->flag & CS_TREE_NODE_BOOL)
        cs_log_printf(log, "%svalue: %s\n", shift,
                      ((bool *)node->value)[0] == true ? "true" : "false");
      else
        cs_log_printf(log, "%svalue: %s\n", shift, (char *)node->value);
      break;

    default:
      {
        const int  n_pass = node->size / n_element_by_line;
        const int  n_last = node->size - n_pass*n_element_by_line;
        cs_log_printf(log, "%svalue: >\n", shift);

        if (node->flag & CS_TREE_NODE_INT) {

          int  *v = (int *)node->value;
          for (int i = 0; i < n_pass; i++) {
            cs_log_printf(log, "%s", shift);
            for (int j = 0; j < n_element_by_line; j++)
              cs_log_printf(log, "%d", v[n_element_by_line*i + j]);
            cs_log_printf(log, "\n");
          }
          if (n_last > 0) {
            cs_log_printf(log, "%s", shift);
            for (int j = 0; j < n_last; j++)
              cs_log_printf(log, "%d", v[n_element_by_line*n_pass + j]);
            cs_log_printf(log, "\n");
          }

        }
        else if (node->flag & CS_TREE_NODE_REAL) {

          cs_real_t  *v = (cs_real_t *)node->value;
          for (int i = 0; i < n_pass; i++) {
            cs_log_printf(log, "%s", shift);
            for (int j = 0; j < n_element_by_line; j++)
              cs_log_printf(log, "%-6.4e", v[n_element_by_line*i + j]);
            cs_log_printf(log, "\n");
          }
          if (n_last > 0) {
            cs_log_printf(log, "%s", shift);
            for (int j = 0; j < n_last; j++)
              cs_log_printf(log, "%-6.4e", v[n_element_by_line*n_pass + j]);
            cs_log_printf(log, "\n");
          }

        }
        else if (node->flag & CS_TREE_NODE_BOOL) {

          bool  *v = (bool *)node->value;
          for (int i = 0; i < n_pass; i++) {
            cs_log_printf(log, "%s", shift);
            for (int j = 0; j < n_element_by_line; j++)
              cs_log_printf(log, "%s", (v[n_element_by_line*i + j] == true ?
                                        "true" : "false"));
            cs_log_printf(log, "\n");
          }
          if (n_last > 0) {
            cs_log_printf(log, "%s", shift);
            for (int j = 0; j < n_last; j++)
              cs_log_printf(log, "%s",
                            (v[n_element_by_line*n_pass + j] == true) ?
                            "true" : "false");
            cs_log_printf(log, "\n");
          }
        }
        else /* value is a string */
          bft_error(__FILE__, __LINE__, 0,
                    "%s: Array of strings is not handled\n", __func__);

      }
      break;

    } /* Switch on node->size */

  } /* Dump value */

  cs_log_printf(log, "%sflag: %d\n", shift, node->flag);
  if (node->desc != nullptr)
    cs_log_printf(log, "%sdesc: |\n%s\n", shift, node->desc);

  if (shift != _shift)
    CS_FREE(shift);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Dump this node structure.
 *
 * \param[in]  log    indicate which log file to use
 * \param[in]  depth  shift to apply when printing
 */
/*----------------------------------------------------------------------------*/

void
cs::tree::node::dump
(
  cs_log_t  log,
  int       depth
) const
{
  _node_dump(log, depth, this);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Retrieve the pointer to a node matching a given path from this node.
 *
 * \param[in]  path  string describing the path access
 *
 * \return pointer to the node, or nullptr if not found
 */
/*----------------------------------------------------------------------------*/

cs::tree::node *
cs::tree::node::get_node
(
  const char *path
)
{
  if (path == nullptr || strlen(path) == 0)
    return this;

  return _find_node(this, path);
}

const cs::tree::node *
cs::tree::node::get_node
(
  const char *path
) const
{
  if (path == nullptr || strlen(path) == 0)
    return this;

  return _find_node(const_cast<node *>(this), path);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Count number of nodes sharing a given path from this node.
 *
 * \param[in]  path  string describing the path access
 *
 * \return number of nodes sharing path
 */
/*----------------------------------------------------------------------------*/

int
cs::tree::node::get_node_count
(
  const char *path
) const
{
  int retval = 0;

  if (path != nullptr) {
    const node *tn = this;

    if (strlen(path) != 0)
      tn = this->get_node(path);

    while (tn != nullptr) {
      retval += 1;
      tn = tn->get_next_of_name();
    }
  }

  return retval;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Retrieve pointer to a node matching a given sub-path from this node.
 *
 * \param[in]  sub_path  string describing the path access
 *
 * \return pointer to the first matching node, or nullptr if not found
 */
/*----------------------------------------------------------------------------*/

cs::tree::node *
cs::tree::node::find_node
(
  const char *sub_path
)
{
  if (sub_path == nullptr || strlen(sub_path) == 0)
    return this;

  return _find_sub_node(this, sub_path);
}

const cs::tree::node *
cs::tree::node::find_node
(
  const char *sub_path
) const
{
  if (sub_path == nullptr || strlen(sub_path) == 0)
    return this;

  return _find_sub_node(const_cast<node *>(this), sub_path);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Count descendants matching a given sub-path from this node.
 *
 * \param[in]  sub_path  string describing the path access
 *
 * \return number of matching nodes
 */
/*----------------------------------------------------------------------------*/

int
cs::tree::node::get_sub_count
(
  const char *sub_path
) const
{
  int retval = 0;

  for (node *tn = const_cast<node *>(this)->find_node(sub_path);
       tn != nullptr;
       tn = cs::tree::find_node_next(const_cast<node *>(this), tn, sub_path)) {
    retval += 1;
  }

  return retval;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Count descendants with a given name from this node.
 *
 * \param[in]  sub_name  node name searched for
 *
 * \return number of matching nodes
 */
/*----------------------------------------------------------------------------*/

int
cs::tree::node::get_sub_count_simple
(
  const char *sub_name
) const
{
  int retval = 0;

  for (node *tn = const_cast<node *>(this)->find_node_simple(sub_name);
       tn != nullptr;
       tn = cs::tree::find_node_next_simple(const_cast<node *>(this),
                                            tn, sub_name)) {
    retval += 1;
  }

  return retval;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Add a node to a tree from this node.
 *
 * This node is located at "path" from this node, with the path
 * separator indicated by a "/".
 *
 * Exits on error if a node already exists on this path.
 *
 * \param[in]  path  string describing the path access
 *
 * \return  pointer to the new node
 */
/*----------------------------------------------------------------------------*/

cs::tree::node *
cs::tree::node::add_node
(
  const char *path
)
{
  cs::tree::node *_node = this->get_node(path);

  if (_node != nullptr)
    bft_error(__FILE__, __LINE__, 0, " %s: node %s already exists.",
              __func__, path);

  return _find_or_create_node(this, path);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Retrieve the pointer to a node, adding it if not present.
 *
 * \param[in]  path  string describing the path access
 *
 * \return  pointer to the node, or null if not found
 */
/*----------------------------------------------------------------------------*/

cs::tree::node *
cs::tree::node::get_or_add_node
(
  const char *path
)
{
  node *_node = this->get_node(path);
  if (_node == nullptr)
    _node = _find_or_create_node(this, path);

  return _node;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Create and add a node in a tree below this node.
 *
 * \param[in]  child_name  name of the node to add
 *
 * \return  pointer to the new node in the tree structure
 */
/*----------------------------------------------------------------------------*/

cs::tree::node *
cs::tree::node::add_child
(
  const char *child_name
)
{
  /* Allocate a new node */
  auto  *n = new cs::tree::node(child_name);

  /* The current node is a child of this with no successor */
  n->parent = this;
  n->next = nullptr;

  /* Locate the child among other children */
  auto  *child = this->children; /* First child */
  if (child == nullptr) { /* First child is this node */
    this->children = n;
    n->prev = nullptr;
  }
  else {
    while (child->next != nullptr)
      child = child->next;
    child->next = n;
    n->prev = child;
  }

  return n;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Create and add a node in a tree at the right of this node.
 *
 * \param[in]  name  name of the node to add
 *
 * \return  pointer to the new node in the tree structure
 */
/*----------------------------------------------------------------------------*/

cs::tree::node *
cs::tree::node::add_sibling
(
  const char *sibling_name
)
{
  /* Allocate a new node */
  auto  *n = new cs::tree::node(sibling_name);

  n->parent = this->parent;

  n->next = this->next;
  n->prev = this;
  if (this->next != nullptr)
    this->next->prev = n;
  this->next = n;

  return n;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Retrieve the pointer to the next node matching a given sub-path
 *         and following a given node in a depth-first order.
 *
 * This node is located at "path" from the given node or one of its
 * descendants, with the path separator indicated by a "/".
 *
 * If current is nullptr, this function behaves as \ref cs_tree_find_node.
 *
 * \param[in]  root      pointer to the root node where we start searching
 * \param[in]  current   pointer to the current node
 * \param[in]  sub_path  string describing the path access
 *
 * \return  pointer to the next matching node, or null if not found
 */
/*----------------------------------------------------------------------------*/

cs::tree::node *
cs::tree::find_node_next(cs::tree::node  *root,
                         cs::tree::node  *current,
                         const char      *sub_path)
{
  if (root == nullptr)
    return nullptr;
  if (sub_path == nullptr)
    return root;
  if (strlen(sub_path) == 0)
    return root;

  cs::tree::node *retval = nullptr;

  if (current != nullptr) {

    const char *p = sub_path;
    while (*p == '/')
      p++;

    /* Search descendants first */
    if (current->children != nullptr)
      retval = _find_sub_node(current->children, p);

    /* Then search siblings or parents */
    if (retval == nullptr) {

      cs::tree::node *tn = current;

      /* Determine sub-path to check if first part of path matches */
      size_t l = 0;
      while (p[l] != '/' && p[l] != '\0')
        l++;

      while (retval == nullptr && tn != root && tn != nullptr) {
        if (tn->next != nullptr) {
          tn = tn->next;
          if (tn != nullptr) {
            /* Search on same level if first part of path matches */
            if (l > 0) {
              if (strncmp(tn->name, p, l) == 0) {
                if (strlen(tn->name) == l) {
                  if (p[l] == '\0')
                    retval = tn;
                  else
                    retval = _find_node(tn, p+l);
                }
              }
            }
            if (retval == nullptr)
              retval = _find_sub_node(tn, p);
          }
        }
        else
          tn = tn->parent;
      }
    }

  }

  else
    retval = _find_sub_node(root, sub_path);

  return retval;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Retrieve the pointer to a node's descendants matching a given name.
 *
 * In case of multiple nodes sharing the given path, the first such node
 * is returned, using a depth-first search.
 *
 * \param[in]  descendent_name  node name searched for
 *
 * \return pointer to the first matching node, or null if not found
 */
/*----------------------------------------------------------------------------*/

cs::tree::node *
cs::tree::node::find_node_simple
(
  const char *descendant_name
)
{
  if (descendant_name == nullptr || strlen(descendant_name) == 0)
    return this;

  return _find_sub_node_simple(this, descendant_name);
}

const cs::tree::node *
cs::tree::node::find_node_simple
(
  const char *descendant_name
) const
{
  if (descendant_name == nullptr || strlen(descendant_name) == 0)
    return this;

  return _find_sub_node_simple(const_cast<node *>(this), descendant_name);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Retrieve the pointer to the next node with a given name
 *         and following a given node in a depth-first order.
 *
 * This function is similar to \ref cs_tree_find_node_next,
 * but is simpler (as it assumes a simple name instead of a more general path)
 * and should thus be faster.
 *
 * If current is nullptr, this function behaves as \ref cs_tree_find_node.
 *
 * \param[in]  root     pointer to the root node where we start searching
 * \param[in]  current  pointer to the current node
 * \param[in]  name     node name searched for
 *
 * \return pointer to the next matching node, or null if not found
 */
/*----------------------------------------------------------------------------*/

cs::tree::node *
cs::tree::find_node_next_simple(cs::tree::node  *root,
                                cs::tree::node  *current,
                                const char      *name)
{
  if (root == nullptr)
    return nullptr;
  if (name == nullptr)
    return root;
  if (strlen(name) == 0)
    return root;

  cs::tree::node *retval = nullptr;

  if (current != nullptr) {

    /* Search descendants first */
    if (current->children != nullptr)
      retval = _find_sub_node_simple(current->children, name);

    /* Then search siblings or parents */
    if (retval == nullptr) {

      cs::tree::node *tn = current;

      /* Determine sub-path to check if first part of path matches */

      while (retval == nullptr && tn != root && tn != nullptr) {
        if (tn->next != nullptr) {
          tn = tn->next;
          if (tn != nullptr) {
            /* Check for match on same level first */
            if (strcmp(tn->name, name) == 0)
              retval = tn;
            else
              retval = _find_sub_node_simple(tn, name);
          }
        }
        else
          tn = tn->parent;
      }
    }

  }

  else
    retval = _find_sub_node_simple(root, name);

  return retval;
}

/*----------------------------------------------------------------------------*/
